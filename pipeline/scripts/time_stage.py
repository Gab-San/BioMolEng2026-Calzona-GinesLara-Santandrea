"""Append wall time and process-group resource usage to a pipeline report."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
import os
from pathlib import Path
import signal
import subprocess
import sys
from threading import Event
from time import monotonic


PROC = Path("/proc")
TICKS_PER_SECOND = os.sysconf("SC_CLK_TCK")
PAGE_MIB = os.sysconf("SC_PAGE_SIZE") / 1024**2
CPU_COUNT = os.cpu_count()
RAM_MIB = os.sysconf("SC_PHYS_PAGES") * PAGE_MIB
HOST_INTERVAL = 0.25
GPU_INTERVAL = 1.0


def group_processes(group):
    for directory in PROC.iterdir():
        if not directory.name.isdecimal():
            continue
        try:
            # The command name in stat can contain spaces and parentheses.
            fields = (directory / "stat").read_bytes().rsplit(b")", 1)[1].split()
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
        if int(fields[2]) == group:
            yield int(directory.name), fields


def host_snapshot(group):
    ticks = pages = 0
    for _, fields in group_processes(group):
        # Include already-waited children so their CPU time survives their exit.
        ticks += sum(map(int, fields[11:15]))
        pages += int(fields[21])
    return ticks / TICKS_PER_SECOND, pages * PAGE_MIB


def sample_host(group, started, stop):
    previous_time = started
    previous_cpu = 0.0
    previous_ram = None
    ram_integral = ram_peak = cpu_peak = 0.0
    while not stop.is_set():
        cpu, ram = host_snapshot(group)
        sampled = monotonic()
        if stop.is_set():
            break
        interval = sampled - previous_time
        if previous_ram is None:
            previous_ram = ram
        if interval >= HOST_INTERVAL / 2:
            cpu_peak = max(cpu_peak, (cpu - previous_cpu) / interval)
        ram_integral += previous_ram * interval
        ram_peak = max(ram_peak, ram)
        previous_time, previous_cpu, previous_ram = sampled, cpu, ram
        stop.wait(HOST_INTERVAL)

    return previous_time, previous_cpu, previous_ram, ram_integral, ram_peak, cpu_peak


def nvidia_smi(*args):
    return subprocess.check_output(
        ["nvidia-smi", *args], stderr=subprocess.DEVNULL, text=True, timeout=3
    )


def gpu_snapshot(output, devices, stage_pids):
    """Read SM utilization and framebuffer use by column name across drivers."""
    columns = {}
    seen = set()
    busy = dict.fromkeys(devices, 0)
    memory = 0
    sm_available = memory_available = True
    for line in output.splitlines():
        if line.startswith("#"):
            fields = line[1:].split()
            if "gpu" in fields and "pid" in fields:
                columns = {name: index for index, name in enumerate(fields)}
            continue

        fields = line.split()
        if not fields or not columns:
            continue
        device = fields[columns["gpu"]]
        if device not in devices:
            continue
        seen.add(device)
        pid = fields[columns["pid"]]
        if not pid.isdecimal() or int(pid) not in stage_pids:
            continue

        sm = fields[columns["sm"]] if "sm" in columns else "-"
        framebuffer = fields[columns["fb"]] if "fb" in columns else "-"
        if sm.isdecimal():
            busy[device] += int(sm)
        else:
            sm_available = False
        if framebuffer.isdecimal():
            memory += int(framebuffer)
        else:
            memory_available = False

    if seen != devices:
        return None, None
    gpu = sum(min(value, 100) for value in busy.values()) / 100 if sm_available else None
    return gpu, memory if memory_available else None


def sample_gpu(group, stop):
    unavailable = (None, None, None)
    if stop.is_set():
        return unavailable, unavailable
    try:
        output = nvidia_smi("--query-gpu=index,memory.total", "--format=csv,noheader,nounits")
        devices = {}
        for line in output.splitlines():
            index, capacity = (field.strip() for field in line.split(","))
            devices[index] = float(capacity) if capacity.isdecimal() else None
    except (OSError, ValueError, subprocess.SubprocessError):
        return unavailable, unavailable

    if not devices:
        return unavailable, unavailable
    totals = [0.0, 0.0]
    peaks = [0.0, 0.0]
    counts = [0, 0]
    while not stop.is_set():
        started = monotonic()
        try:
            stage_pids = {pid for pid, _ in group_processes(group)}
            output = nvidia_smi("pmon", "-s", "um", "-c", "1")
            if stop.is_set():
                break
            stage_pids.update(pid for pid, _ in group_processes(group))
            values = gpu_snapshot(output, devices.keys(), stage_pids)
        except (OSError, IndexError, subprocess.SubprocessError):
            break

        for index, value in enumerate(values):
            if value is not None:
                totals[index] += value
                peaks[index] = max(peaks[index], value)
                counts[index] += 1
        stop.wait(max(0, GPU_INTERVAL - (monotonic() - started)))

    vram_capacity = sum(devices.values()) if None not in devices.values() else None
    capacities = (len(devices), vram_capacity)
    return tuple(
        (total / count, peak, capacity) if count else (None, None, capacity)
        for total, peak, count, capacity in zip(totals, peaks, counts, capacities)
    )


def measure(command):
    stop = Event()
    started = monotonic()
    with subprocess.Popen(command, process_group=0) as stage:
        def forward(signum, _frame):
            with suppress(ProcessLookupError):
                os.killpg(stage.pid, signum)

        handlers = {sig: signal.signal(sig, forward) for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)}
        try:
            with ThreadPoolExecutor(max_workers=2) as sampler:
                host = sampler.submit(sample_host, stage.pid, started, stop)
                gpu = sampler.submit(sample_gpu, stage.pid, stop)
                try:
                    _, status, usage = os.wait4(stage.pid, 0)
                    finished = monotonic()
                    stage.returncode = os.waitstatus_to_exitcode(status)
                finally:
                    stop.set()
        finally:
            for sig, previous in handlers.items():
                signal.signal(sig, previous)

    elapsed = finished - started
    cpu_seconds = usage.ru_utime + usage.ru_stime
    cpu_avg = cpu_seconds / elapsed
    sampled, sampled_cpu, ram, ram_integral, ram_peak, cpu_peak = host.result()
    tail = finished - sampled
    if tail >= HOST_INTERVAL / 2:
        cpu_peak = max(cpu_peak, (cpu_seconds - sampled_cpu) / tail)
    if CPU_COUNT:
        cpu_peak = min(cpu_peak, CPU_COUNT)
    if ram is not None:
        ram_integral += ram * tail
    ram_avg = ram_integral / elapsed if ram is not None else None
    ram_peak = max(ram_peak, usage.ru_maxrss / 1024)
    gpu_usage, vram_usage = gpu.result()
    return stage.returncode, elapsed, (
        ("CPU", "cores", cpu_avg, max(cpu_peak, cpu_avg), CPU_COUNT),
        ("GPU", "GPUs", *gpu_usage),
        ("RAM", "MiB", ram_avg, ram_peak, RAM_MIB),
        ("VRAM", "MiB", *vram_usage),
    )


def format_usage(value, unit, capacity):
    if value is None:
        return "N/A"
    percent = f"{100 * value / capacity:.2f}%" if capacity else "N/A"
    return f"{value:.2f} {unit} ({percent})"


def main():
    report_path, *command = sys.argv[1:]
    stage = Path(command[1]).name
    with Path(report_path).open("a", encoding="utf-8") as report:
        returncode, elapsed, resources = measure(command)
        exit_status = returncode if returncode >= 0 else 128 - returncode
        print(f"\n{stage}\n{'-' * len(stage)}", file=report)
        print(f"Elapsed time   {elapsed:.2f} s  ({elapsed / 60:.2f} min)", file=report)
        print(f"Exit status    {exit_status}\n", file=report)
        print(f"{'Resource':<10}{'Average':>26}{'Peak':>26}", file=report)
        print("-" * 62, file=report)
        for name, unit, average, peak, capacity in resources:
            average_text = format_usage(average, unit, capacity)
            peak_text = format_usage(peak, unit, capacity)
            print(f"{name:<10}{average_text:>26}{peak_text:>26}", file=report)
        if any(average is None or peak is None or not capacity for _, _, average, peak, capacity in resources):
            print("N/A indicates unavailable telemetry, capacity, or samples.", file=report)
    return exit_status


if __name__ == "__main__":
    sys.exit(main())
