# DEBUG ONLY (debug/processing-hang-dump) - do not merge.
# Registers a SIGUSR1 handler that dumps every thread's Python stack, in the pytest process and in every forked
# child (e.g. multiprocessing.Pool workers). scripts/debug_hang_watchdog.py sends the signal from outside.
import faulthandler
import os
import signal

DUMP_DIR = "/tmp/hangdump"
os.makedirs(DUMP_DIR, exist_ok=True)
_files = []


def _register(role):
    f = open(os.path.join(DUMP_DIR, f"{os.getpid()}-{role}.txt"), "w")  # noqa: SIM115
    _files.append(f)  # keep the file object alive
    faulthandler.register(signal.SIGUSR1, file=f, all_threads=True, chain=False)


_register("pytest")
os.register_at_fork(after_in_child=lambda: _register("child"))
