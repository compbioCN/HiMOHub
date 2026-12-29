"""One untrusted matrix per process. No application or model credentials inherited."""

import os, sys, resource, json, ctypes as c, errno
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
resource.setrlimit(resource.RLIMIT_CPU, (210, 220))
resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
resource.setrlimit(resource.RLIMIT_AS, (5 * 1024**3,) * 2)
resource.setrlimit(resource.RLIMIT_FSIZE, (0, 0))
import formats51, engine51


def sandbox(query):
    # Linux Landlock ABI >=1. Disallow file creation and unrelated reads, even for native readers.
    libc = c.CDLL(None, use_errno=True)

    class Rule(c.Structure):
        _pack_ = 1
        _fields_ = [("allowed", c.c_uint64), ("parent", c.c_int)]

    def check(x):
        if x < 0:
            raise RuntimeError("isolation")
        return x

    abi = check(libc.syscall(444, 0, 0, 1))
    rights = c.c_uint64((1 << (13 + (abi >= 2) + (abi >= 3))) - 1)
    tier = check(libc.syscall(444, c.byref(rights), 8, 0))
    for path in [
        query,
        ROOT / "ref51",
        Path(sys.prefix) / "lib",
        Path("/usr/lib"),
        Path("/dev/urandom"),
    ]:
        fd = os.open(path, os.O_PATH | os.O_CLOEXEC)
        rule = Rule(12 if path.is_dir() else 4, fd)
        check(libc.syscall(445, tier, 1, c.byref(rule), 0))
        os.close(fd)
    sec = c.CDLL("libseccomp.so.2")
    sec.seccomp_init.restype = c.c_void_p
    filt = c.c_void_p(sec.seccomp_init(0x7FFF0000))
    if not filt.value:
        raise RuntimeError("filter")
    for name in b"socket socketpair connect execve execveat ptrace process_vm_readv process_vm_writev fork vfork kill mount bpf io_uring_setup".split():
        op = sec.seccomp_syscall_resolve_name(name)
        if op >= 0:
            check(sec.seccomp_rule_add(filt, 0x50000 | errno.EPERM, op, 0))
    check(libc.prctl(38, 1, 0, 0, 0))
    check(libc.syscall(446, tier, 0))
    os.close(tier)
    check(sec.seccomp_load(filt))
    sec.seccomp_release(filt)


def main():
    p = Path(sys.argv[1]).resolve(strict=True)
    sandbox(p)
    try:
        q = formats51.read_query(p, "query" + p.suffix)
        result = engine51.analyze(q.X, q.genes, q.cells, q.scale)
        result["meta"].update(format=q.format, source=q.source)
    except formats51.FormatError as exc:
        result = {"error": str(exc)[:230]}
    except ValueError:
        result = {"error": "Check the expression scale, human gene symbols and reference coverage."}
    json.dump(result, sys.stdout, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


if __name__ == "__main__":
    main()
