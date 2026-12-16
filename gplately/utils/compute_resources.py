#
#    Copyright (C) 2026 The University of Sydney, Australia
#
#    This program is free software; you can redistribute it and/or modify it under
#    the terms of the GNU General Public License, version 2, as published by
#    the Free Software Foundation.
#
#    This program is distributed in the hope that it will be useful, but WITHOUT
#    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
#    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
#    for more details.
#
#    You should have received a copy of the GNU General Public License along
#    with this program; if not, write to Free Software Foundation, Inc.,
#    51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
#

"""The CPUs and memory this process may use, for sizing parallel work.

Both answer "how much may *this process* use", not "how much does the machine have". On a
desktop those are the same. On an HPC node, or in a container, the job is usually given a share
of the machine, enforced by CPU affinity and Linux cgroups (SLURM uses both), and sizing work
to the whole machine would oversubscribe it.
"""

import contextlib
import math
import numbers
import os

import numpy as np

# Linux cgroup v1 reports "no limit" as a huge number rather than a word.
_CGROUP_V1_UNLIMITED = 1 << 60

#: The default memory limit for parallel work, as a fraction of the memory this process may
#: use (see `available_memory_bytes`).
DEFAULT_MEMORY_FRACTION = 0.75


def check_max_memory_usage_in_gb(max_memory_usage_in_gb):
    """Raise ValueError unless `max_memory_usage_in_gb` is None or a positive number."""
    if max_memory_usage_in_gb is not None and not (
        not isinstance(max_memory_usage_in_gb, (bool, np.bool_))
        and isinstance(max_memory_usage_in_gb, numbers.Real)
        and math.isfinite(max_memory_usage_in_gb)
        and max_memory_usage_in_gb > 0
    ):
        raise ValueError(
            "max_memory_usage_in_gb must be positive or None, not "
            f"{max_memory_usage_in_gb!r}."
        )


def memory_limit_bytes(max_memory_usage_in_gb=None):
    """The memory limit (bytes) for parallel work.

    `max_memory_usage_in_gb` if given, otherwise `DEFAULT_MEMORY_FRACTION` of the memory this
    process may use. Raises `ValueError` if `max_memory_usage_in_gb` is not a positive number
    (see `check_max_memory_usage_in_gb`).
    """
    check_max_memory_usage_in_gb(max_memory_usage_in_gb)
    if max_memory_usage_in_gb is not None:
        return max_memory_usage_in_gb * 1e9
    return DEFAULT_MEMORY_FRACTION * available_memory_bytes()


def memory_limit_and_budget_bytes(max_memory_usage_in_gb=None, reserve_bytes=0):
    """The memory limit (bytes), and what of it is left for new work.

    The limit is `memory_limit_bytes`'s. It counts this process too, so what is left is the
    limit less what this process already uses and the `reserve_bytes` more it will hold (at
    least 0). Returns ``(limit_bytes, budget_bytes)``.
    """
    limit_bytes = memory_limit_bytes(max_memory_usage_in_gb)
    budget_bytes = max(0.0, limit_bytes - process_memory_bytes() - reserve_bytes)
    return limit_bytes, budget_bytes


# The environment variables that limit the threads of the numerical libraries a process may
# use (OpenMP, and the BLAS implementations), as joblib's loky backend sets for its workers.
_THREAD_LIMIT_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)


@contextlib.contextmanager
def worker_processes(num_workers, num_processes_sharing_cpus=None):
    """A loky process pool of its own, stopped when the ``with`` block is left.

    loky's workers do not re-run the calling script (so it needs no
    ``if __name__ == "__main__":`` guard), take closures (cloudpickle), and are not daemonic
    (so they may start processes of their own). This pool is not joblib's shared, reusable one:
    its workers do not outlive the work (where idle reusable workers would hold their memory
    until loky's timeout), they start in the caller's current working directory, and stopping
    them stops nothing of anyone else's. Leaving the block by an exception (or by closing a
    generator that holds it) kills the workers rather than waiting for their work.

    As joblib does, the threads each worker's numerical libraries may start are limited to its
    share of the CPUs (unless the caller has set the limits itself), so that the workers do
    not oversubscribe them between them. `num_processes_sharing_cpus` is how many processes
    share the CPUs, if not `num_workers` (a worker that starts processes of its own, say).
    """
    from joblib.externals.loky import ProcessPoolExecutor

    threads = max(
        1, available_cpu_count() // max(1, num_processes_sharing_cpus or num_workers)
    )
    env = {
        variable: str(threads)
        for variable in _THREAD_LIMIT_VARIABLES
        if variable not in os.environ
    }
    executor = ProcessPoolExecutor(max_workers=num_workers, env=env)
    try:
        yield executor
    except BaseException:
        executor.shutdown(wait=True, kill_workers=True)
        raise
    executor.shutdown(wait=True)


def available_cpu_count():
    """The number of CPUs this process may use.

    loky's count (through joblib), which respects CPU affinity (as SLURM's
    ``--cpus-per-task`` sets), Linux cgroup CPU quotas (containers) and the
    ``LOKY_MAX_CPU_COUNT`` environment variable. ``os.cpu_count()`` respects none of them.
    """
    from joblib import cpu_count

    return max(1, cpu_count())


def resolve_nprocs(nprocs):
    """The number of processes `nprocs` asks for.

    Parameters
    ----------
    nprocs : int
        A positive number of processes, or a negative number counting back from all the CPUs
        this process may use: ``-1`` for all of them, ``-2`` for all but one, and so on. The
        same meaning as :class:`gplately.TopologySeafloorGrid`'s ``nprocs``.

    Returns
    -------
    int
        At least 1.

    Raises
    ------
    TypeError
        If `nprocs` is not an integer.
    ValueError
        If `nprocs` is zero.
    """
    if isinstance(nprocs, bool) or not isinstance(nprocs, numbers.Integral):
        raise TypeError(f"nprocs must be an integer, not {type(nprocs).__name__}")
    nprocs = int(nprocs)
    if nprocs == 0:
        raise ValueError(
            "nprocs must not be zero: use a positive number of processes, or -1 for all "
            "CPUs, -2 for all but one, and so on."
        )
    if nprocs > 0:
        return nprocs
    return max(1, available_cpu_count() + 1 + nprocs)


def available_memory_bytes(
    cgroup_root="/sys/fs/cgroup", environ=None, proc_self_cgroup=None
):
    """The memory (bytes) this process may use.

    The machine's physical memory, or less where something limits the process to less: a
    Linux cgroup memory limit (how SLURM and containers enforce memory), or, failing that, the
    memory SLURM says it allocated the job on this node.

    Parameters
    ----------
    cgroup_root : str, optional
        Where the cgroup filesystem is mounted. For testing.
    environ : mapping, optional
        The environment to read SLURM's variables from. Defaults to ``os.environ``.
    proc_self_cgroup : str, optional
        The file listing this process's cgroups. Defaults to ``/proc/self/cgroup``. For
        testing.
    """
    import psutil

    limits = [psutil.virtual_memory().total]
    cgroup_limit = _cgroup_memory_limit_bytes(cgroup_root, proc_self_cgroup)
    if cgroup_limit is not None:
        limits.append(cgroup_limit)
    slurm_limit = _slurm_memory_limit_bytes(os.environ if environ is None else environ)
    if slurm_limit is not None:
        limits.append(slurm_limit)
    return min(limits)


def process_memory_bytes():
    """The memory (resident set size, bytes) this process is using now."""
    import psutil

    return psutil.Process().memory_info().rss


def _cgroup_memory_limit_bytes(cgroup_root="/sys/fs/cgroup", proc_self_cgroup=None):
    """The tightest cgroup memory limit on this process (bytes), or None if there is none.

    A process's cgroup is listed in ``/proc/self/cgroup``, and a limit set on any ancestor of
    it applies too (a SLURM job's step sits several levels below the job's limit), so every
    level up to the root is checked. Both cgroup v2 (``memory.max``) and v1
    (``memory/memory.limit_in_bytes``) are read. Returns None on systems without cgroups.
    """
    if proc_self_cgroup is None:
        proc_self_cgroup = "/proc/self/cgroup"
    try:
        with open(proc_self_cgroup) as f:
            lines = f.read().splitlines()
    except OSError:
        lines = []

    # (directory holding the limit file, limit file name) for this process's cgroup, by
    # version. With no /proc/self/cgroup (or inside a container whose cgroup is mounted at the
    # root) only the root is checked.
    candidates = []
    for line in lines:
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        _, controllers, path = parts
        if controllers == "":
            candidates.append((cgroup_root, "memory.max", path))
        elif "memory" in controllers.split(","):
            candidates.append(
                (os.path.join(cgroup_root, "memory"), "memory.limit_in_bytes", path)
            )
    if not candidates:
        candidates = [
            (cgroup_root, "memory.max", "/"),
            (os.path.join(cgroup_root, "memory"), "memory.limit_in_bytes", "/"),
        ]

    tightest = None
    for root, filename, path in candidates:
        directory = path.strip("/")
        while True:
            limit = _read_cgroup_memory_limit(os.path.join(root, directory, filename))
            if limit is not None and (tightest is None or limit < tightest):
                tightest = limit
            if not directory:
                break
            directory = os.path.dirname(directory)
    return tightest


def _read_cgroup_memory_limit(filename):
    try:
        with open(filename) as f:
            text = f.read().strip()
    except OSError:
        return None
    if text in ("", "max"):
        return None
    try:
        limit = int(text)
    except ValueError:
        return None
    if limit <= 0 or limit >= _CGROUP_V1_UNLIMITED:
        return None
    return limit


def _slurm_memory_limit_bytes(environ):
    """The memory SLURM allocated this job on this node (bytes), or None outside SLURM.

    SLURM reports it in megabytes, either per node (``SLURM_MEM_PER_NODE``) or per CPU
    (``SLURM_MEM_PER_CPU``, times the job's CPUs on this node). Zero means all of the node's
    memory (``--mem=0``), so it is no limit.
    """
    megabyte = 1024 * 1024
    try:
        if environ.get("SLURM_MEM_PER_NODE"):
            limit = int(environ["SLURM_MEM_PER_NODE"]) * megabyte
        elif environ.get("SLURM_MEM_PER_CPU") and environ.get("SLURM_CPUS_ON_NODE"):
            limit = (
                int(environ["SLURM_MEM_PER_CPU"])
                * int(environ["SLURM_CPUS_ON_NODE"])
                * megabyte
            )
        else:
            return None
    except ValueError:
        return None
    return limit if limit > 0 else None


def results_as_completed(executor, function, argument_tuples, max_in_flight=None):
    """Run ``function(*arguments)`` on `executor` for each of `argument_tuples`, and yield each
    result as soon as it is done, in whatever order.

    Besides the result being handed over, at most `max_in_flight` calls are submitted and not
    yet handed over at a time (all of them, if None): each is replaced as its result is handed
    over (just before, so its worker stays busy), so if the caller is slower than the workers,
    finished results wait for it in bounded numbers rather than piling up. A result is not
    kept here once it has been handed over and the caller has moved on.
    """
    from concurrent.futures import FIRST_COMPLETED, wait

    if max_in_flight is not None and max_in_flight < 1:
        raise ValueError(f"max_in_flight must be at least 1, not {max_in_flight!r}")
    remaining = iter(argument_tuples)
    limit = float("inf") if max_in_flight is None else max_in_flight
    pending = set()

    def submit_next():
        for arguments in remaining:
            pending.add(executor.submit(function, *arguments))
            return

    while len(pending) < limit and _submitted_another(pending, submit_next):
        pass
    while pending:
        done, _ = wait(pending, return_when=FIRST_COMPLETED)
        pending.difference_update(done)
        while done:
            future = done.pop()
            # Replace it before handing its result over, so its worker stays busy.
            submit_next()
            result = future.result()
            del future
            yield result
            del result


def _submitted_another(pending, submit_next):
    """Submit the next call, if there is one; return whether there was."""
    before = len(pending)
    submit_next()
    return len(pending) > before
