# Sourced by every Allrun: finds SU2 (or downloads v8.6.0 once) and unpacks the case's mesh.
SU2=${SU2_BIN:-$HOME/su2/bin/SU2_CFD}
if [ ! -x "$SU2" ]; then        # SU2 v8.6.0, OpenMP build for Linux (needs a CPU with AVX2)
    mkdir -p "$HOME/su2" && ( cd "$HOME/su2" &&
        curl -fsSL -o su2.zip https://github.com/su2code/SU2/releases/download/v8.6.0/SU2_v8.6.0_linux64-omp.zip &&
        python3 -c "import zipfile; zipfile.ZipFile('su2.zip').extractall('.')" && rm su2.zip && chmod +x bin/* ) || exit 1
fi
mesh() {   # aerospike or bell
    [ -f mesh.su2 ] || xz -dc "$(dirname "${BASH_SOURCE[0]}")/mesh/$1.su2.xz" > mesh.su2 || exit 1
}
