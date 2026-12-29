"""Process independent samples concurrently, retaining manifest order."""
import multiprocessing
import os
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from itertools import islice


def add_threads(parser):
    def positive(raw):
        n = int(raw)
        if n < 1:
            raise ValueError("Expected a positive worker count")
        return n

    parser.add_argument("--threads", type=positive, default=os.getenv("THREADS", "1"),
                        help="Maximum sample worker processes (default THREADS or 1)")


def ordered_jobs(worker, jobs, threads, count):
    if threads < 1:
        raise ValueError("threads must be positive")
    n = min(threads, count)
    if n <= 1:
        yield from map(worker, jobs)
        return
    # Spawn avoids inheriting the complete Panaroo index in each worker.
    jobs = iter(jobs)
    with ProcessPoolExecutor(n, mp_context=multiprocessing.get_context("spawn")) as pool:
        pending = deque(pool.submit(worker, job) for job in islice(jobs, n))
        for job in jobs:
            result = pending.popleft().result()
            pending.append(pool.submit(worker, job))
            yield result
        while pending:
            yield pending.popleft().result()
