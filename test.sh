#!/usr/bin/env bash
# Run the pyensembl test suite with a memory- and CPU-aware pytest-xdist
# worker count and machine-wide local serialization across OpenVax repos.
#
# Protections:
#   - Cross-repo local lock (flock): serializes concurrent local ./test.sh
#     runs across OpenVax checkouts on the same machine (auto-released by
#     the OS kernel on exit/crash; skipped in CI or nested test runs).
#   - Memory budget: uses free+speculative pages on macOS (excluding
#     inactive pages that overcommit busy Macs), reserves RAM_RESERVE_GB
#     for the OS/IDE, and fails safe to 1 worker when the probe fails.
#   - No crash-respawn hydra: adds --max-worker-restart=0 under xdist.
#   - Safe -n guard: rejects -n auto / -n logical / -n N > WORKERS.
#   - BLAS/OpenMP thread pinning to 1 per worker to avoid N×K oversubscription.
#
# Tunables (env vars):
#   PER_WORKER_GB            per-worker memory budget in GB (default: 1.5)
#   RAM_RESERVE_GB           RAM reserved for OS/apps in GB (default: 4 locally, 0 in CI)
#   TEST_SH_MIN              floor on workers (default: 1)
#   TEST_SH_MAX              hard ceiling on workers (default: unset)
#   TEST_SH_ALLOW_CONCURRENT set to 1 to skip the machine-wide local test lock
#   OPENVAX_TEST_LOCK_FILE   override lock file path

set -eo pipefail

PER_WORKER_GB="${PER_WORKER_GB:-1.5}"
if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" ]]; then
    RAM_RESERVE_GB="${RAM_RESERVE_GB:-0}"
else
    RAM_RESERVE_GB="${RAM_RESERVE_GB:-4}"
fi
TEST_SH_MIN="${TEST_SH_MIN:-1}"
TEST_SH_MAX="${TEST_SH_MAX:-0}"
TEST_SH_ALLOW_CONCURRENT="${TEST_SH_ALLOW_CONCURRENT:-0}"
OPENVAX_TEST_LOCK_FILE="${OPENVAX_TEST_LOCK_FILE:-/tmp/openvax-pytest-${UID:-$(id -u)}.lock}"

log() { printf '[test.sh] %s\n' "$*" >&2; }

if [[ -z "${PYTHON:-}" ]]; then
    if [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
        PYTHON="${VIRTUAL_ENV}/bin/python"
    elif [[ -x ".venv/bin/python" ]]; then
        PYTHON=".venv/bin/python"
    else
        PYTHON="python"
    fi
fi

# Pin BLAS/OpenMP/Accelerate/loky threads to 1 per xdist worker.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
export NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-1}"
export POLARS_MAX_THREADS="${POLARS_MAX_THREADS:-1}"
export RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-1}"
export LOKY_MAX_CPU_COUNT="${LOKY_MAX_CPU_COUNT:-1}"

case "$(uname -s)" in
    Darwin) OS=macos ;;
    Linux)  OS=linux ;;
    *)      OS=unknown ;;
esac

cpu_count() {
    local n=""
    if command -v getconf >/dev/null 2>&1; then
        n=$(getconf _NPROCESSORS_ONLN 2>/dev/null || true)
    fi
    if [[ -z "$n" && "$OS" == "macos" ]]; then
        n=$(sysctl -n hw.logicalcpu 2>/dev/null || true)
    fi
    if [[ -z "$n" && -r /proc/cpuinfo ]]; then
        n=$(grep -c '^processor' /proc/cpuinfo 2>/dev/null || true)
    fi
    if [[ -z "$n" || "$n" -lt 1 ]]; then n=1; fi
    echo "$n"
}

cpu_cap() {
    local c="$1"
    if   (( c <= 1 )); then echo 1
    elif (( c <= 3 )); then echo $(( c - 1 ))
    else                    echo $(( c - 2 ))
    fi
}

# Use macOS memory_pressure when available (accounts for compressed/wired
# memory), falling back to vm_stat (free + speculative + purgeable + half
# of inactive, avoiding full-inactive overcommit on busy Macs).
mac_available_bytes() {
    local mp=""
    if command -v memory_pressure >/dev/null 2>&1; then
        mp=$(memory_pressure -Q 2>/dev/null | awk '
            /The system has [0-9]+/ { total = $4 }
            /System-wide memory free percentage:/ {
                gsub(/%/, "", $NF); pct = $NF
            }
            END {
                if (total > 0 && pct != "") printf "%.0f\n", total * pct / 100.0
            }
        ' || true)
        if [[ "$mp" =~ ^[0-9]+$ ]] && (( mp > 0 )); then
            echo "$mp"
            return 0
        fi
    fi
    local page_size=""
    page_size=$(getconf PAGESIZE 2>/dev/null || true)
    if [[ -z "$page_size" ]]; then
        page_size=$(sysctl -n hw.pagesize 2>/dev/null || true)
    fi
    [[ "$page_size" =~ ^[0-9]+$ ]] && (( page_size > 0 )) || return 1
    vm_stat 2>/dev/null | awk -v ps="$page_size" '
        /Pages free/        { gsub(/\./, "", $3); free = $3; found=1 }
        /Pages speculative/ { gsub(/\./, "", $3); spec = $3 }
        /Pages purgeable/   { gsub(/\./, "", $3); purg = $3 }
        /Pages inactive/    { gsub(/\./, "", $3); inact = $3 }
        END { if (!found) exit 1; printf "%.0f\n", (free + spec + purg + 0.5 * inact) * ps }
    '
}

linux_available_bytes() {
    [[ -r /proc/meminfo ]] || return 1
    awk '
        /^MemAvailable:/ { print $2 * 1024; found=1; exit }
        END              { if (!found) exit 1 }
    ' /proc/meminfo
}

available_bytes() {
    case "$OS" in
        macos) mac_available_bytes ;;
        linux) linux_available_bytes ;;
        *)     return 1 ;;
    esac
}

# Acquire machine-wide local serialization lock unless in CI, opted out, or nested.
acquire_local_lock() {
    if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" || "$TEST_SH_ALLOW_CONCURRENT" == "1" ]]; then
        return 0
    fi
    if [[ -n "${OPENVAX_TEST_LOCK_OWNER:-}" ]] && kill -0 "${OPENVAX_TEST_LOCK_OWNER}" 2>/dev/null; then
        return 0
    fi
    exec 9>>"$OPENVAX_TEST_LOCK_FILE"
    "$PYTHON" -c '
import fcntl, os, sys, time
lock_path, repo, owner = sys.argv[1], sys.argv[2], sys.argv[3]
fd = 9
try:
    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    try:
        with open(lock_path, "r", errors="replace") as f:
            holder = f.read().strip() or "unknown"
    except OSError:
        holder = "unknown"
    sys.stderr.write(f"[test.sh] waiting for active local test run ({holder})...\n")
    sys.stderr.flush()
    fcntl.flock(fd, fcntl.LOCK_EX)
os.ftruncate(fd, 0)
os.lseek(fd, 0, os.SEEK_SET)
now = time.strftime("%H:%M:%S")
os.write(fd, f"pid={owner} repo={repo} started={now}\n".encode())
' "$OPENVAX_TEST_LOCK_FILE" "pyensembl" "$$" 2>&1 || return $?
    export OPENVAX_TEST_LOCK_OWNER="$$"
}

acquire_local_lock

# Memory and load may have changed while waiting for another suite.
CPUS=$(cpu_count)
if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" ]]; then
    CPU_CAP=$CPUS
else
    CPU_CAP=$(cpu_cap "$CPUS")
fi

avail=""
if avail=$(available_bytes 2>/dev/null) && [[ -n "$avail" ]]; then
    MEM_CAP=$(awk -v b="$avail" -v g="$PER_WORKER_GB" -v r="$RAM_RESERVE_GB" 'BEGIN {
        usable = b / 1024^3 - r
        n = int(usable / g)
        if (n < 1) n = 1
        print n
    }')
    AVAIL_GB=$(awk -v b="$avail" 'BEGIN { printf "%.1f", b / 1024^3 }')
    mem_note="ram_free=${AVAIL_GB}GB reserve=${RAM_RESERVE_GB}GB mem_cap=${MEM_CAP}"
else
    MEM_CAP=1
    mem_note="ram_free=? (probe unavailable) mem_cap=1-safe-fallback"
fi

if (( CPU_CAP < MEM_CAP )); then WORKERS=$CPU_CAP; else WORKERS=$MEM_CAP; fi
if (( TEST_SH_MAX > 0 && WORKERS > TEST_SH_MAX )); then WORKERS=$TEST_SH_MAX; fi
if (( WORKERS < TEST_SH_MIN )); then WORKERS=$TEST_SH_MIN; fi

# Inspect caller arguments and PYTEST_ADDOPTS for explicit -n / --numprocesses.
CALLER_N=""
check_n_arg() {
    local val="$1"
    if [[ "$val" =~ ^[0-9]+$ ]]; then
        if (( val > WORKERS )); then
            log "refusing -n ${val}: exceeds safe cap workers=${WORKERS} (omit -n or pass -n 0..${WORKERS})"
            exit 64
        fi
        CALLER_N="$val"
    else
        log "refusing -n ${val}: use test.sh's safe cap (workers=${WORKERS}) or pass -n 0..${WORKERS}"
        exit 64
    fi
}

parse_args=("$@")
if [[ -n "${PYTEST_ADDOPTS:-}" ]]; then
    # shellcheck disable=SC2206
    parse_args+=(${PYTEST_ADDOPTS})
fi
i=0
while (( i < ${#parse_args[@]} )); do
    arg="${parse_args[$i]}"
    case "$arg" in
        -n|--numprocesses)
            i=$(( i + 1 ))
            if (( i < ${#parse_args[@]} )); then
                check_n_arg "${parse_args[$i]}"
            fi
            ;;
        -n*)
            check_n_arg "${arg#-n}"
            ;;
        --numprocesses=*)
            check_n_arg "${arg#--numprocesses=}"
            ;;
    esac
    i=$(( i + 1 ))
done

COV_FLAGS=(--cov=pyensembl/ --cov-report=term-missing)
case " $* ${PYTEST_ADDOPTS:-} " in
    *" --no-cov "*)
        COV_FLAGS=()
        ;;
esac

XDIST_FLAGS=()
if "$PYTHON" -c "import xdist" 2>/dev/null; then
    # A single slot runs in this interpreter. Honor explicit -n overrides.
    if [[ -z "$CALLER_N" ]] && (( WORKERS > 1 )); then
        XDIST_FLAGS=(-n "$WORKERS")
    fi
    case " $* ${PYTEST_ADDOPTS:-} " in
        *" --max-worker-restart"*) ;;
        *)
            if [[ "$CALLER_N" != "0" && ( -n "$CALLER_N" || "$WORKERS" -gt 1 ) ]]; then
                XDIST_FLAGS+=(--max-worker-restart=0)
            fi
            ;;
    esac
    log "platform=${OS} cpus=${CPUS} cpu_cap=${CPU_CAP} ${mem_note} per_worker=${PER_WORKER_GB}GB"
    log "workers=${CALLER_N:-$WORKERS} → exec ${PYTHON} -m pytest ${XDIST_FLAGS[*]} ${COV_FLAGS[*]} tests $*"
else
    log "platform=${OS} cpus=${CPUS} (pytest-xdist not installed; running serial)"
    log "→ exec ${PYTHON} -m pytest ${COV_FLAGS[*]} tests $*"
fi

exec "$PYTHON" -m pytest "${XDIST_FLAGS[@]}" "${COV_FLAGS[@]}" tests "$@"
