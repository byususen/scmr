"""Compile solver.cpp for this computer. Needs g++ or clang++ (on Windows: Rtools)."""
import os, shutil, subprocess, sys
from pathlib import Path

here = Path(__file__).resolve().parent
rtools = Path('C:/rtools45/x86_64-w64-mingw32.static.posix/bin/g++.exe')
compiler = os.environ.get('CXX') or shutil.which('g++') or shutil.which('clang++') or (str(rtools) if rtools.exists() else None)
if not compiler:
    sys.exit('No C++ compiler found. Install one or set CXX.')
target = here/('solver.dll' if os.name == 'nt' else 'solver.so')
flags = ['-std=c++11', '-O3', '-shared'] + (['-static'] if os.name == 'nt' else ['-fPIC'])
env = dict(os.environ, PATH=str(Path(compiler).parent) + os.pathsep + os.environ['PATH'])
subprocess.run([compiler, *flags, str(here/'solver.cpp'), '-o', str(target)], check=True, env=env)
print('Built', target.name)
