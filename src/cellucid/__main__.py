"""``python -m cellucid``: the ``cellucid`` command, for an environment whose commands are not on the path."""

import sys

from cellucid.cli import main

if __name__ == "__main__":
    sys.exit(main())
