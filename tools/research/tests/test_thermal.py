"""Thermal guard of long runs: pause the computation when the CPU is hot."""
import os
import pathlib
import signal
import subprocess
import sys
import threading
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import thermal  # noqa: E402


def sleeper(marker):
    return [sys.executable, "-c", f"import time; time.sleep(0.2); open({str(marker)!r}, 'w').close(); print('done')"]


def test_hysteresis():
    guard = thermal.Guard(pause_c=85, resume_c=72)
    assert [guard.update(t) for t in (80, 85, 80, 73, 72, 84)] == [False, True, True, True, False, False]


def test_a_hot_cpu_pauses_the_process_until_it_cools(tmp_path):
    sensor, marker = tmp_path / "temp", tmp_path / "marker"
    sensor.write_text("95000\n")
    cooler = threading.Timer(1.0, lambda: sensor.write_text("60000\n"))
    started = time.time()
    cooler.start()
    result = thermal.run(sleeper(marker), sensor=sensor, pause_c=85, resume_c=72, interval=0.05)
    assert result.returncode == 0 and result.stdout.strip() == "done"
    assert marker.stat().st_mtime - started >= 0.9, "the process must not advance while the CPU is hot"
    assert result.paused_seconds >= 0.8


def test_a_cool_cpu_or_a_missing_sensor_never_pauses(tmp_path):
    sensor = tmp_path / "temp"
    sensor.write_text("50000\n")
    for path in (sensor, None):
        result = thermal.run(sleeper(tmp_path / "marker"), sensor=path, interval=0.05)
        assert result.returncode == 0 and result.paused_seconds == 0


def test_one_logical_cpu_per_physical_core_first():
    cores = {0: 0, 1: 0, 2: 1, 3: 1, 4: 2, 5: 2}
    assert thermal.spread(cores, 2) == [0, 2]
    assert thermal.spread(cores, 4) == [0, 1, 2, 4]
    assert thermal.spread(cores, 99) == sorted(cores)
    assert thermal.spread({c: c for c in os.sched_getaffinity(0)}, 1) == [min(os.sched_getaffinity(0))]


def test_watching_resumes_a_process_that_was_left_paused(tmp_path):
    sensor, marker = tmp_path / "temp", tmp_path / "marker"
    sensor.write_text("60000\n")
    process = subprocess.Popen(sleeper(marker), stdout=subprocess.DEVNULL)
    os.kill(process.pid, signal.SIGSTOP)
    reaper = threading.Thread(target=process.wait)
    reaper.start()
    thermal.watch(process.pid, sensor, interval=0.05)
    reaper.join(timeout=5)
    assert process.returncode == 0 and marker.exists()


def test_output_is_logged_and_echoed_while_the_process_runs(tmp_path):
    log, lines, seen = tmp_path / "run.log", [], {}
    script = ("import sys, time; print('first', flush=True); time.sleep(1.2); "
              "print('late', file=sys.stderr, flush=True); print('last', flush=True)")

    def watch():
        deadline = time.monotonic() + 5
        while "first" not in (log.read_text() if log.exists() else "") and time.monotonic() < deadline:
            time.sleep(0.02)
        seen["at"] = time.monotonic() if log.exists() else float("inf")

    watcher = threading.Thread(target=watch)
    watcher.start()
    result = thermal.run([sys.executable, "-c", script], log=log, echo=lines.append, interval=0.05)
    finished = time.monotonic()
    watcher.join(timeout=5)
    assert finished - seen["at"] >= 0.8, "the log must grow while the process is still running"
    assert lines == ["first", "late", "last"], "stdout and stderr are echoed line by line, in order"
    assert log.read_text().split() == ["first", "late", "last"]
    assert result.returncode == 0 and result.stdout.split() == ["first", "late", "last"]
