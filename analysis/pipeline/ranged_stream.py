# Stream the first MAX bytes of a remote file to stdout using parallel HTTP range requests with retries.
import sys
import os
import time
import threading
import urllib.request
import queue
import tempfile

url, max_bytes = sys.argv[1], int(float(sys.argv[2]))
chunk = int(float(sys.argv[3])) if len(sys.argv) > 3 else 256 * 2**20
par = int(sys.argv[4]) if len(sys.argv) > 4 else 8
tmp = tempfile.mkdtemp(dir=sys.argv[5] if len(sys.argv) > 5 else None)
starts = list(range(0, max_bytes, chunk))
done = {}
cv = threading.Condition()
todo = queue.Queue()
for i, s in enumerate(starts):
    todo.put((i, s))
stop = False

def fetch(i, s):
    path = os.path.join(tmp, f"{i}.part")
    for attempt in range(120):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={s}-{min(s + chunk, max_bytes) - 1}"})
            with urllib.request.urlopen(req, timeout=120) as r, open(path, "wb") as o:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    o.write(b)
            if os.path.getsize(path) == min(s + chunk, max_bytes) - s:
                return path
        except Exception as e:
            print(f"[ranged_stream] chunk {i} attempt {attempt}: {e}", file=sys.stderr)
        time.sleep(min(60, 2 ** attempt))
    raise SystemExit(f"chunk {i} failed")

def worker():
    while not stop:
        try:
            i, s = todo.get_nowait()
        except queue.Empty:
            return
        with cv:  # keep at most 2*par chunks ahead of the writer on disk
            cv.wait_for(lambda: stop or i < nxt[0] + 2 * par)
        if stop:
            return
        try:
            p = fetch(i, s)
        except SystemExit:
            p = None
        with cv:
            done[i] = p
            cv.notify_all()

nxt = [0]
threads = [threading.Thread(target=worker, daemon=True) for _ in range(par)]
for t in threads:
    t.start()
out = sys.stdout.buffer
failed = False
try:
    for i in range(len(starts)):
        with cv:
            cv.wait_for(lambda: i in done)
            p = done.pop(i)
        if p is None:
            print(f"[ranged_stream] giving up at chunk {i}", file=sys.stderr)
            failed = True
            break
        with open(p, "rb") as fh:
            while True:
                b = fh.read(1 << 20)
                if not b:
                    break
                out.write(b)
        os.remove(p)
        with cv:
            nxt[0] = i + 1
            cv.notify_all()
    out.flush()
except BrokenPipeError:
    pass
finally:
    stop = True
    with cv:
        cv.notify_all()
    for f in os.listdir(tmp):
        os.remove(os.path.join(tmp, f))
    os.rmdir(tmp)
    os._exit(1 if failed else 0)
