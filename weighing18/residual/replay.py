"""Run two alternate completion searches in a disposable build directory."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import os
import sys

def main():
    inputs = Path(sys.argv[1]).read_bytes()
    if sha256(inputs).hexdigest() != 'db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412':
        raise ValueError('expected Harada and Munemasa 18.magma')
    here = Path(__file__).resolve().parent
    with TemporaryDirectory() as temp:
        exe = Path(temp) / 'check'
        for suffix, codes in [('', ['']), ('8', ['134', '138', '148', '151', '156'])]:
            src = here / ('residual' + suffix + '.cpp')
            run([os.environ.get('CXX','c++'), '-O3', '-std=c++17', str(src), '-o', str(exe)], check=True)
            report = b''
            for code in codes:
                args = [str(exe)] + ([code] if code else [])
                result = run(args, input=inputs, capture_output=True, cwd=temp, check=True)
                report += result.stdout
                print(result.stdout.decode('ascii'), end='', flush=True)
            if report != (here / ('expected' + suffix + '.txt')).read_bytes():
                raise ValueError('unexpected completion counts for ' + src.name)
    print('Both residual checks agree.')

if __name__ == '__main__':
    main()
