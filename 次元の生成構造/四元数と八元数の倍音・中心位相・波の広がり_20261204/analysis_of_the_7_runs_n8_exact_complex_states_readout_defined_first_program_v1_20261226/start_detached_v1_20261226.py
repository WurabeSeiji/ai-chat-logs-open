#!/usr/bin/env python3
"""Start analyze_the_7_runs_readouts_R1_to_R11_v1_20261226.py as a process detached from the session
(new session, so that it goes on if the editor or the conversation stops).  Log: logs/run_log.txt (appended).
It refuses to start if results/ already has files: one version of the program makes one set of results."""
import os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
prog = os.path.join(here, "analyze_the_7_runs_readouts_R1_to_R11_v1_20261226.py")
res = os.path.join(here, "results")
if os.path.isdir(res) and os.listdir(res):
    raise SystemExit("results/ is not empty; not started (make a new version in a new folder instead of running again)")
os.makedirs(os.path.join(here, "logs"), exist_ok=True)
log = open(os.path.join(here, "logs", "run_log.txt"), "a")
p = subprocess.Popen([sys.executable, "-B", prog, "run"], stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, start_new_session=True, cwd=here)
print("started pid", p.pid)
