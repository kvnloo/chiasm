import os
import sys
from setuptools import Extension, setup
import pybind11


def find_htslib():
    inc_dirs = [pybind11.get_include(), "src/chiasm_core"]
    lib_dirs = []
    hts_root = None

    candidates = [
        os.environ.get("CHIASM_HTSLIB_DIR"),
        os.environ.get("CONDA_PREFIX"),
        sys.prefix,
        "/opt/homebrew",
        "/usr/local",
        "/usr",
    ]
    for prefix in candidates:
        if not prefix:
            continue
        inc = os.path.join(prefix, "include")
        lib = os.path.join(prefix, "lib")
        if os.path.exists(os.path.join(inc, "htslib", "sam.h")):
            if hts_root is None:
                hts_root = prefix
            if inc not in inc_dirs:
                inc_dirs.append(inc)
            if os.path.isdir(lib) and lib not in lib_dirs:
                lib_dirs.append(lib)
    return inc_dirs, lib_dirs, hts_root


def find_macos_libomp():
    for prefix in [
        os.environ.get("LIBOMP_PREFIX"),
        "/opt/homebrew/opt/libomp",
        "/usr/local/opt/libomp",
    ]:
        if prefix and os.path.exists(os.path.join(prefix, "include", "omp.h")):
            return prefix
    return None


inc_dirs, lib_dirs, hts_root = find_htslib()
extra_compile_args = ["-std=c++20", "-O3", "-ffp-contract=off"]
extra_link_args = []
extra_objects = []

static_hts = os.environ.get("CHIASM_HTSLIB_STATIC", "").strip().lower() in ("1", "true", "yes")
libhts_a = os.path.join(hts_root, "lib", "libhts.a") if hts_root else ""

if static_hts and os.path.exists(libhts_a):
    extra_objects.append(libhts_a)
    libs_txt = os.path.join(hts_root, "htslib_libs.txt")
    if os.path.exists(libs_txt):
        with open(libs_txt, "r", encoding="utf-8") as fh:
            libraries = [tok for tok in fh.read().split() if tok]
    else:
        libraries = ["z", "bz2", "lzma"]
    libraries.append("m")
    if sys.platform.startswith("linux"):
        libraries.append("pthread")
else:
    libraries = ["hts", "z", "m"]
    if sys.platform.startswith("linux"):
        libraries.append("pthread")

if sys.platform.startswith("linux"):
    extra_compile_args.append("-fopenmp")
    extra_link_args.append("-fopenmp")
    if not (static_hts and os.path.exists(libhts_a)):
        for ld in lib_dirs:
            extra_link_args.append(f"-Wl,-rpath,{ld}")
elif sys.platform == "darwin":
    omp_prefix = find_macos_libomp()
    if omp_prefix:
        omp_inc = os.path.join(omp_prefix, "include")
        omp_lib = os.path.join(omp_prefix, "lib")
        if omp_inc not in inc_dirs:
            inc_dirs.append(omp_inc)
        if omp_lib not in lib_dirs:
            lib_dirs.append(omp_lib)
        extra_compile_args.extend(["-Xpreprocessor", "-fopenmp"])
        extra_link_args.append("-lomp")
    # Also surface Homebrew xz/bzip2 headers/libs on macOS static builds
    for hb in ("/opt/homebrew/opt/xz/lib", "/usr/local/opt/xz/lib"):
        if os.path.isdir(hb) and hb not in lib_dirs:
            lib_dirs.append(hb)

ext_modules = [
    Extension(
        "chiasm._core",
        sources=["src/chiasm_core/bindings.cpp"],
        include_dirs=inc_dirs,
        library_dirs=lib_dirs,
        libraries=libraries,
        extra_objects=extra_objects,
        extra_compile_args=extra_compile_args,
        extra_link_args=extra_link_args,
        language="c++",
    )
]

setup(ext_modules=ext_modules)
