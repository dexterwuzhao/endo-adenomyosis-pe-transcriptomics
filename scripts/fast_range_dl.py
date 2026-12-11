#!/usr/bin/env python3
"""
fast_range_dl.py - Multi-chunk HTTP Range downloader with integrity verification.
Boosts throughput ~6-8x on per-stream throttled biomedical repositories (NCBI GEO, EBI FIRE, GitHub).
"""
import argparse, gzip, os, subprocess, sys, tarfile, time
import concurrent.futures


def get_remote_size(url: str) -> int:
    out = subprocess.check_output(
        ["curl", "-sI", "-L", "--max-time", "20", url],
        text=True, errors="ignore"
    )
    sizes = []
    for line in out.splitlines():
        if line.lower().startswith("content-length:"):
            try:
                sizes.append(int(line.split(":", 1)[1].strip()))
            except ValueError:
                pass
    return sizes[-1] if sizes else 0


def download_chunked(url: str, dst: str, chunks: int = 8, expected_size: int = 0) -> bool:
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    total = expected_size or get_remote_size(url)
    if total <= 0:
        # Fallback single stream
        subprocess.run(["curl", "-sL", "-C", "-", "--retry", "5", "--max-time", "900", url, "-o", dst], check=True)
        return os.path.exists(dst) and os.path.getsize(dst) > 0

    if os.path.exists(dst) and os.path.getsize(dst) == total:
        print(f"SKIP_OK: {os.path.basename(dst)} ({total/1e6:.2f} MB)", flush=True)
        return True

    n = min(chunks, max(1, total // 262144))
    step = (total + n - 1) // n
    t0 = time.time()

    def fetch_part(i):
        s = i * step
        e = min(total - 1, (i + 1) * step - 1)
        part_len = e - s + 1
        p = f"{dst}.part{i}"
        for attempt in range(1, 6):
            if os.path.exists(p) and os.path.getsize(p) == part_len:
                return p, part_len
            subprocess.run(
                ["curl", "-sL", "--retry", "3", "--retry-delay", "1",
                 "-r", f"{s}-{e}", "--connect-timeout", "15", "--max-time", "300",
                 url, "-o", p],
                check=False
            )
            if os.path.exists(p) and os.path.getsize(p) == part_len:
                return p, part_len
        got = os.path.getsize(p) if os.path.exists(p) else 0
        raise RuntimeError(f"Part {i} failed ({got}/{part_len}) for {url}")

    with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
        parts = list(ex.map(fetch_part, range(n)))

    tmp = dst + ".assembling"
    with open(tmp, "wb") as out:
        for p, _ in parts:
            with open(p, "rb") as inp:
                while True:
                    buf = inp.read(1048576)
                    if not buf:
                        break
                    out.write(buf)
            os.remove(p)
    os.replace(tmp, dst)
    dt = max(0.1, time.time() - t0)
    sz = os.path.getsize(dst)
    # Basic integrity check
    if dst.endswith(".gz"):
        subprocess.run(["gzip", "-t", dst], check=True)
    print(f"OK: {os.path.basename(dst)} ({sz/1e6:.2f} MB) in {dt:.1f}s ({sz/dt/1024:.1f} KB/s)", flush=True)
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("url")
    ap.add_argument("dst")
    ap.add_argument("--chunks", type=int, default=8)
    ap.add_argument("--size", type=int, default=0)
    args = ap.parse_args()
    download_chunked(args.url, args.dst, args.chunks, args.size)
