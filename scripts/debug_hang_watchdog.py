# DEBUG ONLY (debug/processing-hang-dump) - do not merge.
# Every INTERVAL seconds: print the pytest process tree with kernel state, send SIGUSR1 so each process dumps its
# Python stacks (see tests/unit/processing/conftest.py), then print the dumps.
import contextlib
import glob
import os
import signal
import sys
import time

INTERVAL = int(sys.argv[1]) if len(sys.argv) > 1 else 150
DUMP_DIR = "/tmp/hangdump"
printed = {}  # path -> bytes already printed (files stay open in the dumping processes, so never truncate)


def read(path):
    try:
        with open(path, "rb") as f:
            return f.read().decode(errors="replace")
    except OSError:
        return ""


while True:
    time.sleep(INTERVAL)
    procs = []
    for d in glob.glob("/proc/[0-9]*"):
        pid = int(d.rsplit("/", 1)[1])
        cmd = read(f"{d}/cmdline").replace("\0", " ").strip()
        # Only the coverage/pytest Python processes (and their forked children, which share the cmdline).
        # Never signal bash: SIGUSR1 would kill it.
        if "-m pytest" not in cmd or cmd.split(" ", 1)[0].endswith("bash") or pid == os.getpid():
            continue
        stat = read(f"{d}/stat").rsplit(")", 1)[-1].split()
        procs.append((pid, int(stat[1]), stat[0], read(f"{d}/wchan"), len(os.listdir(f"{d}/task")), cmd[:120]))
    print(f"\n==== HANG WATCHDOG t+{INTERVAL}s: {len(procs)} pytest processes", flush=True)
    for pid, ppid, state, wchan, nthreads, cmd in sorted(procs):
        print(f"pid={pid} ppid={ppid} state={state} wchan={wchan} threads={nthreads} cmd={cmd}", flush=True)
    for pid, *_ in procs:
        with contextlib.suppress(ProcessLookupError):
            os.kill(pid, signal.SIGUSR1)
    time.sleep(5)
    for path in sorted(glob.glob(f"{DUMP_DIR}/*.txt")):
        text = read(path)
        new = text[printed.get(path, 0) :]
        printed[path] = len(text)
        if new.strip():
            print(f"\n==== DUMP {path}\n{new}", flush=True)
