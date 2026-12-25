#!/usr/bin/env python3
"""Launch the PlasmidStudio viewer.

    python plasmidstudio.py [--port 8765] [--no-browser]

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
        "--port", type=_port, default=8765,
        help="port on 127.0.0.1 to listen on (default: 8765)",
    )
    parser.add_argument(
        "--no-browser", action="store_true",
        help="do not open a browser window on start",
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
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    # The table is re-validated on every start, in the background, against
    # the cached REBASE file -- a wrong cut position is silent at every
    # other point in the workflow, so the check cannot be something anyone
    # has to remember to run.  It never delays the server coming up, and
    # being offline is not an error.
    if not args.no_rebase_check:
        from app.rebase_check import start_background

        start_background(
            online=not args.rebase_offline,
            force=args.rebase_check_now,
            max_age_days=args.rebase_interval,
        )

    from app.server import serve

    try:
        serve(port=args.port, open_browser=not args.no_browser)
    except OSError as exc:
        print(f"could not start on port {args.port}: {exc}", file=sys.stderr)
        print("another copy may already be running; try --port 8766",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
