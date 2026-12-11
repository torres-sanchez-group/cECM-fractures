#!/bin/bash
set -e  # Exit immediately if a command fails

child_pid=""
cleanup() {
  echo "Interrupted. Terminating job..."
  if [ -n "${child_pid}" ]; then
    # Try graceful stop first
    kill -TERM -- "-${child_pid}" 2>/dev/null || true
    sleep 2
    # Then force
    kill -KILL -- "-${child_pid}" 2>/dev/null || true
  fi
  exit 130
}
trap cleanup INT TERM

usage() {
    cat <<'EOF'
Usage:
  run fractures|strain <30hpf|36hpf|42hpf|48hpf|amhc|tbx5a> [E0..E4] [--key=value ...]
  run ring <compression|necking|fracture> [--key=value ...]

Arguments:
  E0..E4         Embryo replicate for fractures/strain (default: E0). E0 is the embryo shown
                 in the main text; E1..E4 are the supplementary repetitions.
  --key=value    Solver parameter overrides, forwarded verbatim to the executable. To see
                 which parameters exist, and their defaults, append --help after the case:
                 the solver prints its full parameter structure and exits without running.
  -h, --help     Show this message (when given in place of a case).

Examples:
  run fractures 48hpf
  run fractures 30hpf --help                      # list the solver's parameters + defaults
  run fractures 48hpf E3 --deltaT=1e-4
  run strain 36hpf
  run ring necking --help                         # same, for the ring solver
  run ring necking --materialModel=Ogden --thickness=0.35
EOF
}

case "${1:-}" in
    -h|--help|help) usage; exit 0 ;;
esac

# Check if the first argument is "run"
if [ "$1" = "run" ]; then
    case "${2:-}" in
        -h|--help|help) usage; exit 0 ;;
    esac
    if [ -z "$2" ] || [ -z "$3" ]; then
        usage >&2
        exit 1
    fi

    OPTION=$2
    CASE=$3

    # $4 is the optional embryo tag, but anything starting with -- is a solver parameter
    # override rather than an embryo, so it must not be consumed here: `run fractures 48hpf
    # --deltaT=1e-4` still has to default to E0. Once this is done "$@" holds exactly the
    # overrides to forward on to the solver, e.g.
    #   run fractures 48hpf E3 --deltaT=1e-4
    #   run ring necking --materialModel=Ogden --thickness=0.35
    case "${4:-}" in
        ""|--*) EMBRYO=E0; shift 3 ;;
        *)      EMBRYO=$4; shift 4 ;;
    esac

    nprocs=${CECM_NP:-$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)}
    echo "Using $nprocs cores"

    # The ring instability runs (HyperelasticRingInstabilities) are standalone: their "case" is
    # the annulus problem to solve, not an embryo geometry, so they need no time file.
    if [ "$OPTION" = "ring" ]; then
        case "$CASE" in
            "compression") RING_BIN="hlHyperelasticRingInstabilitiesCompression" ;;
            "necking")     RING_BIN="hlHyperelasticRingInstabilitiesNecking" ;;
            "fracture")    RING_BIN="hlHyperelasticRingInstabilitiesFracture" ;;
            *)
                echo "Error: Unknown ring case '$CASE'. Available cases: compression, necking, fracture."
                exit 1
                ;;
        esac

        echo "Running ${CECM_BIN}/${RING_BIN} for case $CASE on ${nprocs} rank(s)..."
        mkdir -p "ring_${CASE}"
        cd "ring_${CASE}"

        setsid mpirun -n "$nprocs" "$RING_BIN" "$@" &
        child_pid=$!
        wait "$child_pid"

        exit 0
    fi

    echo "Running ${OPTION} with case: ${CASE} embryo: ${EMBRYO}"

    # Define the time file path based on the case argument
    case "$CASE" in
        "30hpf") TIME_FILE="${CECM_GEOM}/30hpf/${EMBRYO}/embryo_r40_time.txt" ;;
        "36hpf") TIME_FILE="${CECM_GEOM}/36hpf/${EMBRYO}/embryo_r40_time.txt" ;;
        "42hpf") TIME_FILE="${CECM_GEOM}/42hpf/${EMBRYO}/embryo_r40_time.txt" ;;
        "48hpf") TIME_FILE="${CECM_GEOM}/48hpf/${EMBRYO}/embryo_r40_time.txt" ;;
        "amhc")  TIME_FILE="${CECM_GEOM}/amhc/${EMBRYO}/embryo_r40_time.txt" ;;
        "tbx5a") TIME_FILE="${CECM_GEOM}/tbx5a/${EMBRYO}/embryo_r40_time.txt" ;;
        *)
            echo "Error: Unknown case '$CASE'. Available options: 30hpf, 36hpf, 42hpf, 48hpf amhc tbx5a"
            exit 1
            ;;
    esac

    # Validate EMBRYO value
    case "$EMBRYO" in
        E0|E1|E2|E3|E4)
            ;;
        *)
            echo "Error: Invalid EMBRYO '$EMBRYO'. Allowed values: E0, E1, E2, E3, E4."
            exit 1
            ;;
    esac

    # Execute the correct command based on the option
    if [ "$OPTION" = "fractures" ]; then
        echo "Running ${CECM_BIN}/hlMechanicalFractureModel for case ${CASE} and embryo ${EMBRYO}..."
        mkdir -p "fractures_${CASE}_${EMBRYO}"
        cd "fractures_${CASE}_${EMBRYO}"
        setsid mpirun -n "$nprocs" hlMechanicalFractureModel --timeFile="$TIME_FILE" "$@" &
        child_pid=$!
        wait "$child_pid"
        exit 0
    elif [ "$OPTION" = "strain" ]; then
        echo "Running ${CECM_BIN}/hlStrainAnalysis for case ${CASE} and embryo ${EMBRYO}..."
        mkdir -p "strain_${CASE}_${EMBRYO}"
        cd "strain_${CASE}_${EMBRYO}"
        # remove _time.txt from the time file path
        PREFIX=${TIME_FILE%_time.txt}
        setsid mpirun -n "$nprocs" hlStrainAnalysis --simprefix="$PREFIX" --prefix="cecm_strain" "$@" &
        child_pid=$!
        wait "$child_pid"
        exit 0
    else
        echo "Error: Unknown option '$OPTION'. Available options: fractures, strain, ring."
        exit 1
    fi
else
    if [ -n "$1" ]; then
        echo "Error: unknown command '$1'. Expected: run" >&2
    fi
    usage >&2
    exit 1
fi
