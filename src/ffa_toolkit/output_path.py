"""Shared directory validation for calculations and example export."""

import ntpath
import sys
from collections.abc import Callable, Generator, Mapping
from contextlib import contextmanager
from pathlib import Path, PureWindowsPath
from stat import FILE_ATTRIBUTE_REPARSE_POINT, S_ISDIR, S_ISLNK
from typing import cast

from ryan_core.functions.file_publication import staged_new_output


def _reserved_windows_component(part: str) -> bool:
    is_reserved = cast(Callable[[str], bool] | None, getattr(ntpath, "isreserved", None))
    if is_reserved is not None:
        return is_reserved(part)
    return PureWindowsPath(part).is_reserved() or ":" in part or part.endswith((".", " "))


def validate_output_path(destination: Path) -> Path:
    """Require a new directory beneath an existing, non-redirected parent."""
    if ".." in destination.parts:
        msg = "output directory must not traverse parent components"
        raise ValueError(msg)
    target = destination.absolute()
    if sys.platform == "win32" and any(_reserved_windows_component(part) for part in target.parts[1:]):
        msg = "output path contains a Windows device, stream or ambiguous component"
        raise ValueError(msg)
    for path in reversed(target.parents):
        info = path.lstat()
        if S_ISLNK(info.st_mode) or (
            sys.platform == "win32" and info.st_file_attributes & FILE_ATTRIBUTE_REPARSE_POINT
        ):
            msg = f"output directory must not traverse symbolic links or reparse points: {path}"
            raise ValueError(msg)
        if not S_ISDIR(info.st_mode):
            msg = f"output parent is not a directory: {path}"
            raise NotADirectoryError(msg)
    try:
        target.lstat()
    except FileNotFoundError:
        return target
    msg = f"output directory already exists: {destination}"
    raise FileExistsError(msg)


@contextmanager
def staged_bundle(destination: Path, *, mode: int = 0o700) -> Generator[Path, None, None]:
    """Keep FFA path checks around Core's exclusive, same-filesystem publication."""
    target = validate_output_path(destination)
    with staged_new_output(target) as staging:
        staging.mkdir(mode=mode)
        yield staging
        validate_output_path(target)


def publish_bundle(destination: Path, files: Mapping[str, bytes], *, mode: int = 0o700) -> None:
    """Publish a complete set of flat, application-named files together."""
    with staged_bundle(destination, mode=mode) as staging:
        for name, content in files.items():
            if not name or name in {".", ".."} or PureWindowsPath(name).name != name:
                msg = f"Invalid bundle filename: {name!r}"
                raise ValueError(msg)
            with (staging / name).open("xb") as stream:
                stream.write(content)
