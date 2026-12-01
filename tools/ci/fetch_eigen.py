"""Eigen 3.4.0 for the wheel builds, into the directory given (default /tmp/eigen3).

gitlab.com, where Eigen is released, answers 503 now and then (2026-12-01:
twice in a row). The download is retried; if it still fails, nothing is
installed and CMake falls back to the thirdparty/eigen submodule
(FlexLabel/CMakeLists.txt), so the build does not depend on gitlab.com.
"""
import pathlib
import shutil
import sys
import tarfile
import tempfile
import time
import urllib.request

URL = "https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz"
dst = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp/eigen3")
for attempt in range(1, 6):
    try:
        data = urllib.request.urlopen(URL, timeout=60).read()
        break
    except OSError as e:
        print(f"Eigen download attempt {attempt} failed: {e}")
        time.sleep(10 * attempt)
else:
    print("Eigen 3.4.0 not downloaded: the build uses the thirdparty/eigen submodule")
    sys.exit(0)
tmp = pathlib.Path(tempfile.mkdtemp())
archive = tmp / "eigen.tar.gz"
archive.write_bytes(data)
with tarfile.open(archive) as t:
    t.extractall(tmp / "src")
src = next((tmp / "src").glob("eigen-*"))
shutil.rmtree(dst, ignore_errors=True)
shutil.copytree(src, dst)
print(f"Eigen 3.4.0 in {dst}")
