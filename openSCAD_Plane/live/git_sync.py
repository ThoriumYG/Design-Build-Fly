"""
GitHub sync for the local repo clone (read-only towards GitHub).

Every interval: git fetch; if the current branch is behind its upstream and the
working tree has no uncommitted changes to tracked files, fast-forward it
(git pull --ff-only). Never pushes, never merges, never touches local edits.
"""

import os
import subprocess
import time

ENV = dict(os.environ, GIT_TERMINAL_PROMPT="0")  # never hang on a credential prompt


def git(repo, *args, timeout=60):
    res = subprocess.run(["git", *args], cwd=repo, capture_output=True, text=True,
                         timeout=timeout, env=ENV)
    if res.returncode != 0:
        raise RuntimeError((res.stderr or res.stdout).strip().splitlines()[-1]
                           if (res.stderr or res.stdout).strip() else f"git {args[0]} failed")
    return res.stdout.strip()


def sync(repo, pull=True):
    """One sync step. Returns a status dict for the UI."""
    st = {"checked": time.strftime("%H:%M:%S"), "pulled": [], "warning": None, "error": None}
    try:
        st["branch"] = git(repo, "rev-parse", "--abbrev-ref", "HEAD")
        upstream = git(repo, "rev-parse", "--abbrev-ref", "@{u}")
        st["remote"] = git(repo, "remote", "get-url", upstream.split("/")[0])
        git(repo, "fetch", "--quiet", upstream.split("/")[0])
        behind = int(git(repo, "rev-list", "--count", "HEAD..@{u}"))
        ahead = int(git(repo, "rev-list", "--count", "@{u}..HEAD"))
        st["ahead"] = ahead
        if behind and pull:
            dirty = git(repo, "status", "--porcelain", "--untracked-files=no")
            if dirty:
                st["warning"] = (f"{behind} new commit(s) on GitHub not pulled: "
                                 "you have uncommitted changes in the local repo")
            elif ahead:
                st["warning"] = (f"{behind} new commit(s) on GitHub not pulled: "
                                 f"local branch has {ahead} unpushed commit(s)")
            else:
                log = git(repo, "log", "--format=%h\t%an\t%s", "HEAD..@{u}")
                git(repo, "pull", "--ff-only", "--quiet")
                st["pulled"] = [dict(zip(("hash", "author", "subject"), ln.split("\t", 2)))
                                for ln in log.splitlines() if ln]
                behind = 0
        st["behind"] = behind
        st["head"] = git(repo, "log", "-1", "--format=%h\t%an\t%ar\t%s")
    except Exception as e:  # offline, no upstream, ...
        st["error"] = str(e)
    return st
