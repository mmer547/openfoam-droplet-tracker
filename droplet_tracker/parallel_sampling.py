"""Partition VTK interpolation work by cell, keeping one LRU cache per process."""
import os
import struct
import subprocess
import sys
from pathlib import Path


MIN_BATCH = 16


def sampling_plan(count, workers=0, cell_cache_size=0):
    """Zero selects automatic sizing. Cache capacity is shared across the workers."""
    if type(workers) is not int or not 0 <= workers <= 16:
        raise ValueError("並列数は自動または 1 ～ 16 の整数を指定してください。")
    if type(cell_cache_size) is not int or not 0 <= cell_cache_size <= sys.maxsize:
        raise ValueError("セルキャッシュは自動または正の整数を指定してください。")
    cache = cell_cache_size or min(8192, max(1024, count*16))
    # Mesh replicas and per-step IPC outweigh the benefit for short batches.
    automatic = min(4, os.cpu_count() or 1, max(1, count//1024))
    return (1 if count < MIN_BATCH else min(workers or automatic, cache)), cache


def capacity(total, workers, rank):
    return total//workers + int(rank < total % workers)


# Private pipes only carry native arrays. pvpython redirects sys.stdin/stdout to
# VTK text streams, so open the inherited binary file descriptors explicitly.
SIZE = struct.Struct("=q")


def receive(stream, length):
    data = stream.read(length)
    if len(data) != length:
        raise RuntimeError("セル探索プロセスとの通信が途切れました。計算ログを確認してください。")
    return data


def serve(marker, index, size):
    import numpy as np
    from track_particles import CellSampler, Flow
    sampler = CellSampler(Flow(Path(marker)).field(index), size)
    with os.fdopen(0, "rb", closefd=False) as source, os.fdopen(1, "wb", closefd=False) as out:
        while header := source.read(SIZE.size):
            n, = SIZE.unpack(header)
            ids = np.frombuffer(receive(source, 8*n), dtype=np.int64)
            xyz = np.frombuffer(receive(source, 24*n), dtype=np.float64).reshape(n, 3)
            try:
                _, rows, nodes, coeffs = sampler.stencil(xyz, ids)
            except Exception as exc:
                message = str(exc).encode("utf-8") or b"VTK sampling failed"
                out.write(SIZE.pack(-len(message)))
                out.write(message)
                out.flush()
                return
            out.write(SIZE.pack(len(rows)))
            out.write(rows)
            out.write(nodes)
            out.write(coeffs)
            out.flush()


class ParallelSampler:
    """Keep rank zero in the tracker. All fields and time integration stay there."""

    def __init__(self, local, marker, index, workers, cache):
        self.local = local
        self.children = []
        command = [sys.executable]
        if Path(sys.executable).stem.lower() == "pvpython":
            command.append("--disable-registry")
        # Run from the project root so imports also work when launched from a case directory.
        root = Path(__file__).resolve().parents[1]
        command.extend(["-m", "droplet_tracker.parallel_sampling", str(Path(marker).resolve()), str(index)])
        env = dict(os.environ, VTK_SMP_MAX_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        try:
            for rank in range(1, workers):
                size = capacity(cache, workers, rank)
                self.children.append(subprocess.Popen(
                    [*command, str(size)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env, cwd=root))
        except BaseException:
            self.close()
            raise

    def close(self):
        for child in self.children:
            if child.poll() is None:
                child.terminate()
        for child in self.children:
            child.wait()
            child.stdout.close()
            try:
                child.stdin.close()
            except BrokenPipeError:
                pass
        self.children.clear()

    def stencil(self, xyz):
        import numpy as np
        # FindCell is only a candidate. Each owner still checks the closed shell,
        # neighbouring cells and the original interpolation bounds.
        if len(xyz) < MIN_BATCH:
            return self.local.stencil(xyz)
        find = self.local.locator.FindCell
        ids = np.fromiter((find(p) for p in xyz), dtype=np.int64, count=len(xyz))
        owners = ids % (len(self.children)+1)
        pending = []
        for rank, child in enumerate(self.children, 1):
            pos = np.flatnonzero(owners == rank)
            if len(pos):
                child.stdin.write(SIZE.pack(len(pos)))
                child.stdin.write(ids[pos])
                child.stdin.write(np.ascontiguousarray(xyz[pos], dtype=np.float64))
                child.stdin.flush()
                pending.append((pos, child.stdout))
        local = np.flatnonzero(owners == 0)
        _, rows, nodes, coeffs = self.local.stencil(xyz[local], ids[local])
        parts = [(local[rows], nodes, coeffs)]
        for pos, stream in pending:
            n, = SIZE.unpack(receive(stream, SIZE.size))
            if n < 0:
                raise ValueError(receive(stream, -n).decode("utf-8"))
            size = np.dtype(int).itemsize*n
            rows = np.frombuffer(receive(stream, size), dtype=int)
            nodes = np.frombuffer(receive(stream, size), dtype=int)
            coeffs = np.frombuffer(receive(stream, 8*n), dtype=np.float64)
            parts.append((pos[rows], nodes, coeffs))
        # Rows map back to the original particle IDs. A row belongs to one
        # process only, so the floating-point sum for each particle is unchanged.
        rows, nodes, coeffs = (np.concatenate(column) for column in zip(*parts))
        valid = np.zeros(len(xyz), dtype=bool)
        valid[rows] = True
        return valid, rows, nodes, coeffs


if __name__ == "__main__":
    try:
        serve(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
    except BrokenPipeError:
        pass  # The GUI cancelled the parent calculation.
