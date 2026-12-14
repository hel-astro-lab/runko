# Copyright 2025 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Nano unittest library for MPI related tests.
"""

from dataclasses import dataclass
import inspect
import os
import sys


import runko


def _rank() -> int:
    return runko.default_runtime().mpi_rank()


def _gather_error_msgs(msg: str):
    msgs = runko.default_runtime().mpi_gather(msg, root=0)

    if _rank() == 0:
        concatted_msg = "\n"
        passes = True
        for msg in msgs:
            passes = passes and len(msg) == 0
            concatted_msg += msg

        if not passes:
            print(concatted_msg)
            exit(1)


def format_error_msg(msg: str, fi: inspect.FrameInfo) -> str:
    path = fi.filename

    pos = getattr(fi, "positions", None)
    header = f"{path}:{fi.lineno}:\n{msg}"

    if not fi.code_context:
        return header

    if len(fi.code_context) != 1:
        raise NotImplementedError()

    raw = fi.code_context[0].rstrip("\n")
    stripped = raw.lstrip()
    indent = len(raw) - len(stripped)
    lines = [header, f"    {stripped}"]

    # Caret underline for the failing expression, only if it's on one line.
    col = pos.col_offset if pos and pos.col_offset is not None else None
    if pos and col is not None and pos.end_col_offset is not None \
            and pos.end_lineno == pos.lineno:
        start = max(col - indent, 0)
        width = max(pos.end_col_offset - col, 1)
        lines.append("    " + " " * start + "^" * width)

    return "\n".join(lines) + "\n"


def caller_location() -> inspect.FrameInfo:
    """Returns frame info of the caller of the function which called this."""
    stack = inspect.stack(context=1)
    try:
        return stack[2]
    except IndexError:
        raise RuntimeError("caller_location must be invoked from a function.")
    finally:
        del stack # Break frame reference cycles (recommended by the docs).


def assertEqual(a, b) -> None:
    """
    Asserts a == b on every rank.

    Has to be called on every rank.
    """
    ok = a == b

    err_msg = ""
    if not ok:
        err_msg = f"rank {_rank()}: {a} != {b}\n"

    _gather_error_msgs(err_msg)

def assertNotEqual(a, b) -> None:
    """
    Asserts a != b on every rank.

    Has to be called on every rank.
    """
    ok = a != b

    err_msg = ""
    if not ok:
        err_msg = f"rank {_rank()}: {a} == {b}\n"

    _gather_error_msgs(err_msg)


@dataclass
class DeferredAssertResult:
    """
    Represents result of deferred assertion result.
    This means that functions returning objects of this class
    do not yet assert on failed test, but store the result in the object.

    These can be checked collectively with assertDeferredResults,
    which will sync accross ranks and assert that they are correct.
    """

    error_msg: str = ""

    def fail(self) -> bool:
        return 0 != len(self.error_msg)


def assertEqualDeferred(a, b) -> DeferredAssertResult:
    """
    Similar to assertEqual but,
    the checking is deferred to assertDeferredResults.
    """

    if a == b:
        return DeferredAssertResult("")
    else:
        msg = format_error_msg(f"{a} != {b}", caller_location())
        return DeferredAssertResult(msg)


def assertLessThanDeferred(a, b) -> DeferredAssertResult:
    if a < b:
        return DeferredAssertResult("")
    else:
        msg = format_error_msg(f"{a} !< {b}", caller_location())
        return DeferredAssertResult(msg)


def assertGreaterThanDeferred(a, b) -> DeferredAssertResult:
    if a > b:
        return DeferredAssertResult("")
    else:
        msg = format_error_msg(f"{a} !> {b}", caller_location())
        return DeferredAssertResult(msg)


def assertDeferredResults(results: list[DeferredAssertResult]) -> None:
    """
    Assert that all given results pass on every rank,
    i.e. has to be called on every rank.
    """

    header = f"on rank {_rank()}:\n"

    concatted_err_msg = ""
    for result in results:
        concatted_err_msg += result.error_msg

    _gather_error_msgs(header + concatted_err_msg if len(concatted_err_msg) != 0 else "")
