import hashlib
from pathlib import Path
from urllib.request import urlopen


DATA = Path(__file__).resolve().parent / 'data'
BASE = 'https://www-wales.ch.cam.ac.uk/~wales/CCD/jon/structures/LJ/points/'
FILES = {
    '38': '61be40be128a801f1f2e8b8c7c047c87e66676d65831957424a132e95ab58454',
    '38i': '4a299690068a3f6296074a855c7324299c877fa70cb7e3eb88c1d57d5ffb0a9a',
}


def verify(contents, expected):
    if hashlib.sha256(contents).hexdigest() != expected:
        raise ValueError('SHA-256 mismatch. Check the upstream version before using it.')


def main():
    for name, digest in FILES.items():
        destination = DATA / f'{name}.txt'
        if destination.exists():
            verify(destination.read_bytes(), digest)
        else:
            with urlopen(BASE + name, timeout=20) as response:
                contents = response.read(32768)
            verify(contents, digest)
            with destination.open('xb') as handle:
                handle.write(contents)
        print(f'Verified {destination.name}: {digest}')


if __name__ == '__main__':
    main()
