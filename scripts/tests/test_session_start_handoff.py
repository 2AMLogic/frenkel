"""Exercise handoff saves and startup hooks with disposable Git worktrees."""

import json
import os
import shutil
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
HOOKS = ROOT / ".claude/skills/repo/hooks"
READER = HOOKS / "session-start-handoff.sh"
BRIDGE = HOOKS / "guard-agy-bridge.sh"
NOTE = ".claude/handoff.md"
CLAUDE_COMMAND = ".claude/commands/repo/handoff.md"
CODEX_SKILL = ".agents/skills/repo-handoff/SKILL.md"


class HandoffTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.scratch = Path(temp.name)
        self.repo = self.scratch / "checkout"
        self.env = dict(
            os.environ,
            GIT_CONFIG_GLOBAL=os.devnull,
            GIT_CONFIG_NOSYSTEM="1",
            GIT_CEILING_DIRECTORIES=str(self.scratch),
            LOOM_ROLE="",
            REPO_HANDOFF_SIBLING_ROOT="",
        )
        for name in ("GIT_DIR", "GIT_COMMON_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE"):
            self.env.pop(name, None)
        subprocess.run(["git", "init", "-q", self.repo], env=self.env, check=True)
        shutil.copyfile(ROOT / ".gitignore", self.repo / ".gitignore")
        (self.repo / "scripts").mkdir()
        shutil.copyfile(ROOT / "scripts/write-handoff.py", self.repo / "scripts/write-handoff.py")
        self.note = self.repo / NOTE
        self.note.parent.mkdir()
        self.cwd = self.repo / "subdirectory"
        self.cwd.mkdir()

    def hook(self, script=READER, source="startup"):
        result = subprocess.run(
            [script],
            input=json.dumps({"source": source, "cwd": str(self.cwd), "hookEventName": "SessionStart"}),
            env=self.env,
            capture_output=True,
            text=True,
            check=True,
            timeout=10,
        )
        self.assertEqual(result.stderr, "")
        return result.stdout

    def save(self, content, document=CLAUDE_COMMAND):
        sections = (ROOT / document).read_text().split("```bash\n")[1:]
        blocks = (section.split("\n```", 1)[0] for section in sections)
        command, = (block for block in blocks if "<complete note>" in block)
        return subprocess.run(
            ["bash", "-c", command.replace("<complete note>", content)],
            cwd=self.repo, env=self.env, capture_output=True, text=True, timeout=10,
        )

    def test_save_creates_and_replaces_a_private_note_both_hooks_read(self):
        for document in (CLAUDE_COMMAND, CODEX_SKILL):
            with self.subTest(document=document):
                content = f"Handoff from {document} with literal $HOME."
                result = self.save(content, document)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(self.note.read_text(), content + "\n")
                info = self.note.lstat()
                self.assertTrue(stat.S_ISREG(info.st_mode))
                self.assertEqual(stat.S_IMODE(info.st_mode), 0o600)
                self.assertEqual(info.st_nlink, 1)
                self.assertEqual(list(self.note.parent.glob(".handoff-*.tmp")), [])
                context = json.loads(self.hook())["hookSpecificOutput"]["additionalContext"]
                self.assertIn(content, context)
                steps = json.loads(self.hook(BRIDGE))["injectSteps"]
                self.assertEqual(steps[0]["systemMessage"]["systemMessage"], context)

    def test_save_preserves_symbolic_and_hard_links_and_their_targets(self):
        target = self.scratch / "placeholder"
        target.write_text("Other file\n")
        for link in (self.note.symlink_to, self.note.hardlink_to):
            with self.subTest(link=link.__name__):
                link(target)
                previous = self.note.lstat()
                result = self.save("New handoff")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("regular file with one link", result.stderr)
                self.assertTrue(os.path.samestat(previous, self.note.lstat()))
                self.assertEqual(target.read_text(), "Other file\n")
                self.assertEqual(list(self.note.parent.glob(".handoff-*.tmp")), [])
                self.note.unlink()

    def test_save_rejects_a_linked_note_directory(self):
        other = self.scratch / "directory"
        other.mkdir()
        other_note = other / self.note.name
        other_note.write_text("Other checkout's note\n")
        self.note.parent.rmdir()
        self.note.parent.symlink_to(other, target_is_directory=True)
        result = self.save("New handoff")
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(other_note.read_text(), "Other checkout's note\n")
        self.assertEqual(list(other.iterdir()), [other_note])

    def test_save_rejects_a_tracked_note_even_with_an_index_override(self):
        self.note.write_text("Tracked content\n")
        subprocess.run(["git", "-C", self.repo, "add", "-f", "--", NOTE], env=self.env, check=True)
        self.env["GIT_INDEX_FILE"] = str(self.scratch / "other-index")
        result = self.save("New handoff")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("must be ignored and untracked", result.stderr)
        self.assertEqual(self.note.read_text(), "Tracked content\n")

    def test_save_rejects_a_negated_ignore_rule(self):
        with (self.repo / ".gitignore").open("a") as ignore:
            ignore.write(f"!/{NOTE}\n")
        result = self.save("New handoff")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("must be ignored and untracked", result.stderr)
        self.assertFalse(self.note.exists())

    def test_ignored_local_note(self):
        self.note.write_text("Local handoff fixture.\n")
        context = json.loads(self.hook(source="resume"))["hookSpecificOutput"]["additionalContext"]
        self.assertIn("----- BEGIN HANDOFF NOTE -----\nLocal handoff fixture.\n", context)
        steps = json.loads(self.hook(BRIDGE))["injectSteps"]
        self.assertEqual(steps[0]["systemMessage"]["systemMessage"], context)
        self.env["LOOM_ROLE"] = "doctor"
        self.assertEqual(self.hook(), "")
        self.assertEqual(json.loads(self.hook(BRIDGE)), {})

    def test_copy_reader_preflight_matches_startup_with_and_without_python(self):
        hooks = self.repo / ".claude/skills/repo/hooks"
        shutil.copytree(HOOKS, hooks)
        (self.repo / ".agents").mkdir()
        shutil.copy(ROOT / ".agents/hooks.json", self.repo / ".agents/hooks.json")
        self.note.write_text("Local preflight fixture.\n")

        # Run the installed instructions. Claude lists checks by mode, so take
        # its copy-reader check (3). Antigravity runs the whole preflight block.
        checks = {}
        for document in (
            CLAUDE_COMMAND,
            CODEX_SKILL,
            ".claude/skills/repo/references/handoff-runtimes.md",
            ".agents/skills/repo/references/handoff-runtimes.md",
        ):
            block = (ROOT / document).read_text().split("```bash\n", 1)[1].split("\n```", 1)[0]
            if not document.endswith("handoff-runtimes.md"):
                block = block[block.index("# 3. "):block.index("# 3L.")]
            checks[document] = block

        bin_dir = self.scratch / "bin"
        bin_dir.mkdir()
        for tool in ("bash", "cat", "dirname", "git", "jq"):
            (bin_dir / tool).symlink_to(shutil.which(tool))
        self.env["PATH"] = str(bin_dir)

        for has_python in (False, True):
            if has_python:
                (bin_dir / "python3").symlink_to(shutil.which("python3"))
            for document, script in checks.items():
                with self.subTest(document=document, has_python=has_python):
                    result = subprocess.run(
                        ["bash", "-c", script], cwd=self.repo, env=self.env,
                        capture_output=True, text=True, timeout=10,
                    )
                    self.assertEqual(result.returncode == 0, has_python, result.stderr)

            with self.subTest(startup=True, has_python=has_python):
                claude = self.hook(hooks / READER.name)
                agy = json.loads(self.hook(hooks / BRIDGE.name))
                if has_python:
                    context = json.loads(claude)["hookSpecificOutput"]["additionalContext"]
                    self.assertIn("Local preflight fixture.", context)
                    self.assertEqual(agy["injectSteps"][0]["systemMessage"]["systemMessage"], context)
                else:
                    self.assertEqual(claude, "")
                    self.assertEqual(agy, {})

    def test_tracked_note_with_ignore_rule(self):
        self.note.write_text("Index fixture.")
        subprocess.run(["git", "-C", self.repo, "add", "-f", "--", NOTE], env=self.env, check=True)
        self.env["GIT_INDEX_FILE"] = str(self.scratch / "other-index")
        self.assertEqual(self.hook(), "")
        self.assertEqual(json.loads(self.hook(BRIDGE)), {})

    def test_unreadable_index(self):
        self.note.touch()
        (self.repo / ".git/index").write_bytes(b"incomplete index")
        self.assertEqual(self.hook(), "")

    def test_negated_ignore_rule(self):
        self.note.touch()
        (self.repo / ".gitignore").write_text(f"/{NOTE}\n!/{NOTE}\n")
        self.assertEqual(self.hook(), "")

    def test_linked_note(self):
        target = self.scratch / "placeholder"
        target.touch()
        self.note.symlink_to(target)
        self.assertEqual(self.hook(), "")

    def test_linked_parent(self):
        other = self.scratch / "directory"
        other.mkdir()
        (other / self.note.name).touch()
        self.note.parent.rmdir()
        self.note.parent.symlink_to(other, target_is_directory=True)
        self.assertEqual(self.hook(), "")

    def test_hard_linked_note(self):
        target = self.scratch / "placeholder"
        target.touch()
        os.link(target, self.note)
        self.assertEqual(self.hook(), "")

    def test_note_outside_git(self):
        self.cwd = self.scratch / "plain-directory"
        other_note = self.cwd / NOTE
        other_note.parent.mkdir(parents=True)
        other_note.touch()
        self.assertEqual(self.hook(), "")

    def test_oversize_local_note(self):
        self.note.write_text("# First heading\n" + "body" * 3000 + "\n## Last heading\n")
        context = json.loads(self.hook())["hookSpecificOutput"]["additionalContext"]
        self.assertIn("OVERSIZE", context)
        self.assertIn("  - First heading\n  - Last heading", context)
        self.assertNotIn("bodybody", context)


if __name__ == "__main__":
    unittest.main()
