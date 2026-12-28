"""Exercise the installed startup hooks with disposable Git worktrees and notes."""

import json
import os
import subprocess
import tempfile
import unittest
from pathlib import Path


HOOKS = Path(__file__).resolve().parents[2] / ".claude/skills/repo/hooks"
READER = HOOKS / "session-start-handoff.sh"
BRIDGE = HOOKS / "guard-agy-bridge.sh"
NOTE = ".claude/handoff.md"


class HandoffReaderTest(unittest.TestCase):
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
        (self.repo / ".gitignore").write_text(f"/{NOTE}\n")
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

    def test_ignored_local_note(self):
        self.note.write_text("Local handoff fixture.\n")
        context = json.loads(self.hook(source="resume"))["hookSpecificOutput"]["additionalContext"]
        self.assertIn("----- BEGIN HANDOFF NOTE -----\nLocal handoff fixture.\n", context)
        steps = json.loads(self.hook(BRIDGE))["injectSteps"]
        self.assertEqual(steps[0]["systemMessage"]["systemMessage"], context)
        self.env["LOOM_ROLE"] = "doctor"
        self.assertEqual(self.hook(), "")
        self.assertEqual(json.loads(self.hook(BRIDGE)), {})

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
