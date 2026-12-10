"""Set this process to BelowNormal (or another class) priority, correctly.

Plain ctypes truncates the GetCurrentProcess() pseudo-handle (-1) to 32 bits, so
SetPriorityClass returns 0 with error 6 (invalid handle). Here the types are set.

usage (path-safe, from any folder):
    import sys, os; sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory")
    import _prio; _prio.below_normal()
"""
import sys

BELOW_NORMAL = 0x4000
IDLE = 0x40


def set_priority(cls=BELOW_NORMAL):
    """Set the priority class of the current process; return True on success, warn on failure."""
    if sys.platform != "win32":
        return False
    import ctypes
    from ctypes import wintypes
    k = ctypes.WinDLL("kernel32", use_last_error=True)
    k.GetCurrentProcess.restype = wintypes.HANDLE
    k.GetCurrentProcess.argtypes = []
    k.SetPriorityClass.restype = wintypes.BOOL
    k.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
    k.GetPriorityClass.restype = wintypes.DWORD
    k.GetPriorityClass.argtypes = [wintypes.HANDLE]
    h = k.GetCurrentProcess()
    ok = bool(k.SetPriorityClass(h, cls)) and k.GetPriorityClass(h) == cls
    if not ok:
        print(f"warning: _prio: SetPriorityClass(0x{cls:x}) failed (error {ctypes.get_last_error()})",
              file=sys.stderr, flush=True)
    return ok


def below_normal():
    return set_priority(BELOW_NORMAL)


if __name__ == "__main__":
    print("ok" if below_normal() else "failed")
