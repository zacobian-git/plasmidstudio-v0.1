#!/usr/bin/env python3
"""Launch the PlasmidStudio viewer.

    python plasmidstudio.py [file ...] [--port 8765] [--browser | --no-browser]

It opens in a window of its own when pywebview is installed, which it
always is in the packaged build, and in the browser when it is not.

The server binds to the loopback interface only, so the sequence you open
never leaves this machine.  This same entry point is what a PyInstaller
build wraps, which is why the argument handling lives here and not in the
server module.

One thing does leave the machine, and it is worth being explicit about:
on start, a background thread re-validates the restriction enzyme table
and, at most once a day, asks rebase.neb.com whether a newer release of
its public data file exists.  Nothing about the open sequence is sent --
the request is a conditional GET of a file anyone can download, and the
usual answer is "not modified".  ``--rebase-offline`` keeps the
validation and drops the network; ``--no-rebase-check`` drops both.

The same thread asks GitHub, at most once a day, whether a newer
PlasmidStudio has been released, so that somebody running an old copy
finds out that a fix exists.  It installs nothing and sends nothing
about this machine or the open sequence: it is a conditional GET of a
public release description.  ``--no-update-check`` drops it.
"""

from __future__ import annotations

import argparse
import sys


def _port(value: str) -> int:
    """A port argparse will reject politely rather than let bind() blow up."""
    number = int(value)
    if not 1 <= number <= 65535:
        raise argparse.ArgumentTypeError("port must be between 1 and 65535")
    return number


def build_parser() -> argparse.ArgumentParser:
    """The command line, separate from running it, so it can be tested."""
    parser = argparse.ArgumentParser(
        prog="plasmidstudio",
        description="Local plasmid map viewer and restriction analysis.",
    )
    parser.add_argument(
        "--port", type=_port, default=None,
        help="port on 127.0.0.1 to listen on, exactly this one "
             "(default: 8765, or the next free port after it)",
    )
    parser.add_argument(
        "--no-browser", action="store_true",
        help="only run the server; open neither a window nor a browser",
    )
    parser.add_argument(
        "--browser", action="store_true",
        help="use the browser rather than a window",
    )
    parser.add_argument(
        "files", nargs="*",
        help="sequence files to open (window only)",
    )

    group = parser.add_argument_group("enzyme table check")
    group.add_argument(
        "--no-rebase-check", action="store_true",
        help="skip the startup check of the enzyme table entirely",
    )
    group.add_argument(
        "--rebase-offline", action="store_true",
        help="validate against the cached REBASE file but never go online",
    )
    group.add_argument(
        "--rebase-check-now", action="store_true",
        help="look for a newer REBASE release now, ignoring the interval",
    )
    group.add_argument(
        "--rebase-interval", type=float, default=1.0, metavar="DAYS",
        help="days between update checks (default: 1)",
    )

    updates = parser.add_argument_group("new releases")
    updates.add_argument(
        "--no-update-check", action="store_true",
        help="never ask whether a newer PlasmidStudio has been released",
    )
    updates.add_argument(
        "--update-check-now", action="store_true",
        help="ask now, ignoring the interval",
    )
    updates.add_argument(
        "--update-interval", type=float, default=1.0, metavar="DAYS",
        help="days between asking about new releases (default: 1)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    # The table is re-validated on every start, in the background, against
    # the cached REBASE file -- a wrong cut position is silent at every
    # other point in the workflow, so the check cannot be something anyone
    # has to remember to run.  It never delays the server coming up, and
    # being offline is not an error.
    # A second launch that only hands its files to the first checks too;
    # it is a daemon thread, and is gone before it gets anywhere.
    if not args.no_rebase_check:
        from app.rebase_check import start_background

        start_background(
            online=not args.rebase_offline,
            force=args.rebase_check_now,
            max_age_days=args.rebase_interval,
        )

    # And whether a newer PlasmidStudio exists.  The program is
    # downloaded from a web page and installed by hand, so nothing
    # otherwise tells anyone that a fix has been released: the copy on
    # disk keeps working, keeps being wrong in whatever way it was
    # wrong, and its user has no way of finding out short of
    # remembering to go and look.  Nothing is installed and nothing
    # about this machine or the open sequence is sent -- see
    # app/update_check.py, which says exactly what the request is.
    if not args.no_update_check:
        from app.update_check import start_background as watch_releases

        watch_releases(
            force=args.update_check_now,
            max_age_days=args.update_interval,
        )

    from app.server import PORT_ATTEMPTS, serve

    # A port named on the command line is an instruction: something is
    # pointed at it. Without one, a busy port means another copy is
    # already running, and a second window is what double-clicking the
    # icon asked for -- so take the next free one rather than refuse.
    port = 8765 if args.port is None else args.port
    attempts = PORT_ATTEMPTS if args.port is None else 1

    if not (args.browser or args.no_browser):
        from app import desktop

        if desktop.available():
            return desktop.run(args.files, port=port, attempts=attempts)

    try:
        serve(port=port, open_browser=not args.no_browser,
              attempts=attempts)
    except OSError as exc:
        print(f"could not start on port {port}: {exc}", file=sys.stderr)
        if attempts == 1:
            print("drop --port to use the next free one instead",
                  file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
