# Certificates for Appendices E and F

Use Python 3.12 with assertions enabled and GCC with signed 128-bit integer support.
Run these commands from this directory.

## Appendix E: exponent 8/3 for arbitrary cuts

    python -B run_83.py

Expected final line: PASS all cuts 8/3 0 128 77600 depth 31.

## Appendix F: exponent 2 on 2|r cuts

    python -B two-stars-all-20261212.py
    python -B two-row-sharp-tangent-20261212.py
    python -B two-row-empty-column-20261212.py
    python -B same-end-83-20261212.py
    g++ -std=c++17 -O3 -static two-row-square-20261212.cpp -o two-row-square
    ./two-row-square

On Windows, compile with -o two-row-square.exe and run ./two-row-square.exe.
The main program builds its interval table from the adjacent header at startup.
Expected main result: PASS square two rows 8 100 nodes 2176230 leaves 1088161 depth 34.
