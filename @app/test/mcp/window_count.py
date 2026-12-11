"""Count DeRivean game windows by title or normal-sized macOS layer, excluding system helpers."""

import ctypes
import os
import subprocess


def window_count(process):
    if os.name == "nt":
        user = ctypes.windll.user32
        owner = ctypes.c_ulong()
        count = 0

        @ctypes.WINFUNCTYPE(ctypes.c_bool, ctypes.c_void_p, ctypes.c_void_p)
        def visit(handle, _):
            nonlocal count
            window = ctypes.c_void_p(handle)
            user.GetWindowThreadProcessId(window, ctypes.byref(owner))
            if owner.value == process.pid:
                title = ctypes.create_unicode_buffer(512)
                user.GetWindowTextW(window, title, len(title))
                if title.value.startswith("DeRivean"):
                    count += 1
            return True

        assert user.EnumWindows(visit, 0)
        return count
    script = f"""
    ObjC.import('CoreGraphics')
    ObjC.deepUnwrap(ObjC.castRefToObject($.CGWindowListCopyWindowInfo(0, 0))).filter(
        w => w.kCGWindowOwnerPID === {process.pid} && w.kCGWindowLayer === 0 &&
             (w.kCGWindowName === "DeRivean" || w.kCGWindowBounds.Height > 64)).length
    """
    return int(subprocess.check_output(["osascript", "-l", "JavaScript", "-e", script]))
