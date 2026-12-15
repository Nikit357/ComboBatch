"""Process clean-up: a finished `combobatch run` always exits (plan h230 261215)."""

from __future__ import annotations

import subprocess
import sys
import textwrap
import time

import psutil
import pytest

from combobatch import procutil
from combobatch.cli import main as main_mod


def _gone(pid: int) -> bool:
    if not psutil.pid_exists(pid):
        return True
    try:
        return psutil.Process(pid).status() == psutil.STATUS_ZOMBIE
    except psutil.NoSuchProcess:
        return True


def _sleeper() -> subprocess.Popen:
    return subprocess.Popen([sys.executable, "-c", "import time; time.sleep(600)"])


class TestKillTree:
    def test_kills_parent_and_grandchild(self):
        script = textwrap.dedent("""
            import subprocess, sys, time
            child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(600)"])
            print(child.pid, flush=True)
            time.sleep(600)
            """)
        parent = subprocess.Popen(
            [sys.executable, "-c", script], stdout=subprocess.PIPE, text=True
        )
        grandchild = int(parent.stdout.readline())
        code = procutil.kill_tree(parent.pid)
        assert code == -9
        time.sleep(0.5)
        assert _gone(parent.pid) and _gone(grandchild)

    def test_a_gone_process_is_not_an_error(self):
        proc = _sleeper()
        proc.kill()
        proc.wait()
        assert procutil.kill_tree(proc.pid) == -9


class TestHardExit:
    def test_exits_past_a_blocked_thread_and_kills_children(self, tmp_path):
        script = textwrap.dedent("""
            import subprocess, sys, threading, time
            from combobatch.procutil import hard_exit
            child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(600)"])
            print(child.pid, flush=True)
            threading.Thread(target=threading.Event().wait).start()  # non-daemon, forever
            hard_exit(7)
            """)
        started = time.monotonic()
        proc = subprocess.Popen(
            [sys.executable, "-c", script], stdout=subprocess.PIPE, text=True
        )
        grandchild = int(proc.stdout.readline())
        try:
            assert proc.wait(timeout=20) == 7
        finally:
            procutil.kill_tree(proc.pid)
        assert time.monotonic() - started < 20
        time.sleep(0.5)
        assert _gone(grandchild)


class TestEntry:
    def test_run_ends_with_a_hard_exit(self, monkeypatch):
        calls = []

        class Exited(Exception):
            pass

        def fake_hard_exit(code):
            calls.append(code)
            raise Exited

        monkeypatch.setattr(main_mod, "main", lambda argv: 4)
        monkeypatch.setattr(procutil, "hard_exit", fake_hard_exit)
        monkeypatch.setattr(sys, "argv", ["combobatch", "run", "--config", "x"])
        with pytest.raises(Exited):
            main_mod.entry()
        assert calls == [4]

    def test_other_commands_exit_normally(self, monkeypatch):
        monkeypatch.setattr(main_mod, "main", lambda argv: 3)
        monkeypatch.setattr(
            procutil, "hard_exit", lambda code: pytest.fail("hard_exit called")
        )
        monkeypatch.setattr(sys, "argv", ["combobatch", "concat"])
        with pytest.raises(SystemExit) as info:
            main_mod.entry()
        assert info.value.code == 3
