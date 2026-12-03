"""Opens the Molecule Viewer in your browser. Needs only Python 3.10 or newer.

  python launch.py

It opens your own build in dist/ if there is one (npm run build), otherwise the online version.
"""

import webbrowser
from pathlib import Path

ROOT = Path(__file__).resolve().parent
VIEWER_URL = 'https://yclen.github.io/molecule-viewer/'


def main() -> None:
    local = ROOT / 'dist' / 'index.html'
    target = local.as_uri() if local.exists() else VIEWER_URL
    print(f'Opening {target}')
    webbrowser.open(target)


if __name__ == '__main__':
    main()
