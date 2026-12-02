# 52_download_myo.py: parallel-chunk downloader for the slow NCBI link
import os
import threading
import urllib.request

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176206/suppl/GSE176206_myo_msx1.h5ad.gz"
OUT = r"D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\raw\GSE176206_myo_msx1.h5ad.gz"
NTHREAD = 8

req = urllib.request.Request(URL, method="HEAD")
with urllib.request.urlopen(req, timeout=30) as r:
    total = int(r.headers["Content-Length"])
print("total bytes:", total, flush=True)

# resume support: existing curl partial
have = os.path.getsize(OUT) if os.path.exists(OUT) else 0
CHUNK = (total - have) // NTHREAD + 1
lock = threading.Lock()
progress = [0]

def fetch(i, start, end):
    while start <= end:
        hi = min(start + 4 * 1024 * 1024 - 1, end)  # 4MB sub-requests, retryable
        for attempt in range(5):
            try:
                rq = urllib.request.Request(URL, headers={"Range": f"bytes={start}-{hi}"})
                with urllib.request.urlopen(rq, timeout=60) as resp:
                    data = resp.read()
                if len(data) != hi - start + 1:
                    raise IOError(f"short read {len(data)}")
                with lock:
                    with open(OUT, "r+b" if start > 0 or os.path.getsize(OUT) >= total else "r+b") as f:
                        f.seek(start)
                        f.write(data)
                    progress[0] += len(data)
                    if progress[0] % (32 * 1024 * 1024) < 4 * 1024 * 1024:
                        print(f"progress: {(have + progress[0]) / total:.1%}", flush=True)
                break
            except Exception as e:
                print(f"chunk{i} retry {attempt}: {e}", flush=True)
        else:
            raise IOError(f"chunk {i} failed permanently")
        start = hi + 1

threads = []
for i in range(NTHREAD):
    s = have + i * CHUNK
    e = min(have + (i + 1) * CHUNK - 1, total - 1)
    if s > e:
        continue
    t = threading.Thread(target=fetch, args=(i, s, e))
    t.start()
    threads.append(t)
for t in threads:
    t.join()
print("size check:", os.path.getsize(OUT), "/", total, flush=True)
print("MYO_DOWNLOAD_DONE" if os.path.getsize(OUT) == total else "MYO_DOWNLOAD_INCOMPLETE", flush=True)
