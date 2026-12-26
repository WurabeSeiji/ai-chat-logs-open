#!/usr/bin/env python3
"""Start the analysis program as a process detached from the session (new session; parent becomes launchd). Log: logs/run_log.txt"""
import os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
prog = os.path.join(here, "analyze_saved_states_of_the_7_runs_shapes_plate_relations_and_criterion_6_measures_20261226.py")
os.makedirs(os.path.join(here, "logs"), exist_ok=True)
log = open(os.path.join(here, "logs", "run_log.txt"), "a")
p = subprocess.Popen([sys.executable, "-B", prog, "run"], stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, start_new_session=True, cwd=here)
print("started pid", p.pid)
