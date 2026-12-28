"""Save a private local handoff from stdin in the current Git worktree."""

import os
import secrets
import shutil
import stat
import subprocess
import sys
from contextlib import suppress


NOTE = "handoff.md"
NOTE_PATH = f".claude/{NOTE}"


def require_ignored(path):
    if subprocess.run(["git", "check-ignore", "-q", "--", path]).returncode != 0:
        raise ValueError(f"{path} must be ignored and untracked")


def destination_info(directory):
    try:
        info = os.stat(NOTE, dir_fd=directory, follow_symlinks=False)
    except FileNotFoundError:
        return None
    if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
        raise ValueError(f"{NOTE_PATH} must be a regular file with one link")
    return info


def save_handoff():
    # Use the current worktree's Git metadata, as the startup reader does.
    for name in ("GIT_DIR", "GIT_COMMON_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE"):
        os.environ.pop(name, None)
    root = subprocess.check_output(["git", "rev-parse", "--show-toplevel"])
    if not os.path.samefile(b".", root.removesuffix(b"\n")):
        raise ValueError("run the handoff writer from the worktree root")

    directory = os.open(".claude", os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        existing = destination_info(directory)
        require_ignored(NOTE_PATH)

        temporary = f".handoff-{secrets.token_hex(16)}.tmp"
        require_ignored(f".claude/{temporary}")
        fd = os.open(temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600, dir_fd=directory)
        try:
            with os.fdopen(fd, "wb") as draft:
                os.fchmod(draft.fileno(), 0o600)
                shutil.copyfileobj(sys.stdin.buffer, draft)
                draft.flush()

                # Check the visible paths again before publishing the draft.
                require_ignored(NOTE_PATH)
                if not os.path.samestat(os.fstat(directory), os.lstat(".claude")):
                    raise ValueError(".claude changed while saving the handoff")
                if destination_info(directory) != existing:
                    raise ValueError(f"{NOTE_PATH} changed while saving the handoff")
                staged = os.fstat(draft.fileno())
                entry = os.stat(temporary, dir_fd=directory, follow_symlinks=False)
                if staged.st_nlink != 1 or not os.path.samestat(staged, entry):
                    raise ValueError("the temporary handoff changed while saving")

                # Rename publishes the full note without writing through the old entry.
                os.replace(temporary, NOTE, src_dir_fd=directory, dst_dir_fd=directory)
        except BaseException:
            with suppress(FileNotFoundError):
                os.unlink(temporary, dir_fd=directory)
            raise
    finally:
        os.close(directory)


if __name__ == "__main__":
    try:
        save_handoff()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Could not save the handoff: {error}")
