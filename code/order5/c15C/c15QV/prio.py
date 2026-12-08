import ctypes
try:
    k = ctypes.windll.kernel32
    k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)  # BELOW_NORMAL
except Exception:
    pass
