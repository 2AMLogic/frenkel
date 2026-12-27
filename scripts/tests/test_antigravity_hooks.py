"""Regression for the deferred Repo Skills Antigravity handoff hook (PR #850)."""

import json
import unittest
from pathlib import Path


class AntigravityHooksTest(unittest.TestCase):
    def test_repo_skills_handoff_is_not_registered_at_startup(self):
        hooks_path = Path(__file__).resolve().parents[2] / ".agents" / "hooks.json"
        hooks = json.loads(hooks_path.read_text(encoding="utf-8"))
        self.assertFalse(
            hooks.get("repo-skills-handoff", {}).get("SessionStart"),
            "Keep the registration deferred until Repo Skills confines handoff reads to the checkout.",
        )
