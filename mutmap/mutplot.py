"""Legacy entry-point shim for Bioconda / v2 compatibility."""

from mutmap.cli import main_mutplot as main

if __name__ == '__main__':
    main()
