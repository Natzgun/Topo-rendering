#!/usr/bin/env python3
"""Keep long computations below a CPU temperature by pausing them (SIGSTOP/SIGCONT).

    thermal.py --pid 1234        watch a process that is already running

Pausing changes no result; it only lengthens the run, so timings taken while the guard
acted are reported together with the paused seconds.
"""
import argparse
import dataclasses
import os
import pathlib
import signal
import subprocess
import threading
import time

PAUSE_C, RESUME_C = 85.0, 72.0


def package_sensor():
    """The CPU package temperature input of coretemp or k10temp, or None."""
    for label in sorted(pathlib.Path("/sys/class/hwmon").glob("hwmon*/temp*_label")):
        if label.read_text().strip() in ("Package id 0", "Tctl"):
            return label.with_name(label.name.replace("_label", "_input"))
    return None


def temperature(sensor):
    try:
        return int(pathlib.Path(sensor).read_text()) / 1000
    except (OSError, ValueError):
        return None


class Guard:
    """Hysteresis: paused from pause_c upwards until the temperature falls to resume_c."""

    def __init__(self, pause_c=PAUSE_C, resume_c=RESUME_C):
        self.pause_c, self.resume_c, self.paused = pause_c, resume_c, False

    def update(self, celsius):
        if celsius is not None:
            self.paused = celsius > self.resume_c if self.paused else celsius >= self.pause_c
        return self.paused


def spread(core_of, count):
    """`count` logical CPUs, one per physical core before any second hyper-thread."""
    first, rest, seen = [], [], set()
    for cpu in sorted(core_of):
        (rest if core_of[cpu] in seen else first).append(cpu)
        seen.add(core_of[cpu])
    return sorted((first + rest)[:count])


def cool_cpus(count):
    def core(cpu):
        path = pathlib.Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/core_id")
        return int(path.read_text()) if path.exists() else cpu
    return spread({cpu: core(cpu) for cpu in os.sched_getaffinity(0)}, count)


@dataclasses.dataclass
class Result:
    returncode: int
    stdout: str
    stderr: str
    paused_seconds: float


def _stream(pipe, log, echo, lines):
    """Copy a process's merged output line by line to its log (flushed) and to `echo`."""
    with log.open("w") as handle:
        for line in pipe:
            lines.append(line)
            handle.write(line)
            handle.flush()
            if echo is not None:
                echo(line.rstrip("\n"))


def run(command, sensor=None, pause_c=PAUSE_C, resume_c=RESUME_C, interval=0.5, preexec=None, log=None,
        echo=None):
    """subprocess.run with captured text output, paused while the CPU is hot.

    With `log`, stdout and stderr are merged and written to that file as they are produced (so a
    long run can be followed with tail -f), and each line is also passed to `echo`.
    """
    merged = log is not None
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT if merged else subprocess.PIPE,
                               text=True, preexec_fn=preexec, start_new_session=True)
    lines, reader = [], None
    if merged:
        pathlib.Path(log).parent.mkdir(parents=True, exist_ok=True)
        reader = threading.Thread(target=_stream, args=(process.stdout, pathlib.Path(log), echo, lines), daemon=True)
        reader.start()
    guard, paused, since = Guard(pause_c, resume_c), 0.0, None
    try:
        while True:
            if sensor is not None:
                stop = guard.update(temperature(sensor))
                if stop and since is None:
                    os.killpg(process.pid, signal.SIGSTOP)
                    since = time.monotonic()
                elif not stop and since is not None:
                    os.killpg(process.pid, signal.SIGCONT)
                    paused += time.monotonic() - since
                    since = None
            try:
                if merged:
                    process.wait(timeout=interval)
                    reader.join()
                    return Result(process.returncode, "".join(lines), "", paused)
                stdout, stderr = process.communicate(timeout=interval)
                return Result(process.returncode, stdout, stderr, paused)
            except subprocess.TimeoutExpired:
                pass
    finally:
        if process.poll() is None:  # Interrupted: never leave a stopped or orphaned computation.
            os.killpg(process.pid, signal.SIGKILL)


def watch(pid, sensor, pause_c=PAUSE_C, resume_c=RESUME_C, interval=0.5):
    """Guard a process started elsewhere; returns the paused seconds when it ends."""
    guard, paused, since = Guard(pause_c, resume_c), 0.0, None
    stopped = False
    try:
        while pathlib.Path(f"/proc/{pid}").exists():
            stop = guard.update(temperature(sensor))
            if stop != stopped:
                os.kill(pid, signal.SIGSTOP if stop else signal.SIGCONT)
                if stop:
                    since = time.monotonic()
                else:
                    paused += time.monotonic() - since
                stopped = stop
            elif not stopped and pathlib.Path(f"/proc/{pid}/stat").read_text().split(") ")[1][0] == "T":
                os.kill(pid, signal.SIGCONT)  # Paused by someone before the watch began.
            time.sleep(interval)
    except (ProcessLookupError, FileNotFoundError):
        pass
    finally:
        if pathlib.Path(f"/proc/{pid}").exists():
            os.kill(pid, signal.SIGCONT)
    return paused


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pid", type=int, required=True)
    parser.add_argument("--max-temp", type=float, default=PAUSE_C)
    parser.add_argument("--resume-temp", type=float, default=RESUME_C)
    args = parser.parse_args(argv)
    sensor = package_sensor()
    if sensor is None:
        parser.error("no CPU package temperature sensor found")
    print(f"paused {watch(args.pid, sensor, args.max_temp, args.resume_temp):.0f} s in total")


if __name__ == "__main__":
    main()
