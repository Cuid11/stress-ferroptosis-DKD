# -*- coding: utf-8 -*-
"""断点续传下载器（NCBI FTP 不稳定时用）"""
import urllib.request, os, time, sys

def download(url, dest, max_retry=30):
    done = os.path.getsize(dest) if os.path.exists(dest) else 0
    # 获取总大小
    for i in range(10):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=30)
            total = int(r.headers.get("Content-Length", "0"))
            break
        except Exception as e:
            print("HEAD retry", i, e); time.sleep(3)
    else:
        total = 0
    while True:
        if total and done >= total:
            break
        headers = {"Range": f"bytes={done}-"} if done else {}
        try:
            req = urllib.request.Request(url, headers=headers)
            r = urllib.request.urlopen(req, timeout=60)
            mode = "ab" if done else "wb"
            with open(dest, mode) as f:
                while True:
                    chunk = r.read(1024 * 256)
                    if not chunk:
                        break
                    f.write(chunk)
                    done += len(chunk)
            if total and done >= total:
                break
        except Exception as e:
            print(f"retry at {done//2**20}MB: {e}")
            time.sleep(3)
    print("done:", dest, done // 2**20, "MB")
    return dest

if __name__ == "__main__":
    download(sys.argv[1], sys.argv[2])
