#!/usr/bin/env bash
# Historical and provisional future workflow; run from any directory.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
MINIFORGE="$PWD/miniforge3"
if [[ -n "${KARAKORAM_MINIFORGE:-}" && "$KARAKORAM_MINIFORGE" != "$MINIFORGE" ]]; then
  echo 'External Miniforge is not supported for the independent workflow.' >&2; exit 1
fi
unset PYTHONPATH PYTHONHOME
export HOME="$PWD/.runtime-home"
export XDG_CACHE_HOME="$PWD/runtime/cache" XDG_CONFIG_HOME="$PWD/runtime/config" XDG_DATA_HOME="$PWD/runtime/share"
export TMPDIR="$PWD/runtime/tmp" MPLCONFIGDIR="$PWD/runtime/matplotlib" PYTHONNOUSERSITE=1
export CONDA_PKGS_DIRS="$MINIFORGE/pkgs" CONDA_ENVS_PATH="$MINIFORGE/envs"
mkdir -p "$HOME" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME" "$XDG_DATA_HOME" "$TMPDIR" "$MPLCONFIGDIR"
case "${1:-help}" in
  inputs) shift; python3 -m karakoram.setup_inputs "$@" ;;
  resources) shift; python3 -m karakoram.parallel "$@" ;;
  rebuild|status)
    action="$1"; shift; python3 -m karakoram.rebuild "$action" "$@" ;;
  verify|analyze)
    action="$1"; shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.rebuild "$action" "$@" ;;
  figures)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.figures "$@" ;;
  setup)
    shift; [[ "$#" -eq 0 ]] || { echo 'Usage: bash workflow.sh setup' >&2; exit 2; }
    bash workflow.sh setup-source ;;
  setup-source|rebuild-reference|rebuild-source)
    mode="$1"; shift
    resolution=5min
    [[ "$mode" != rebuild-reference ]] || resolution=30min
    if [[ "${1:-}" == --resolution ]]; then
      [[ "$#" -eq 2 ]] || { echo 'Expected --resolution 5min or 30min' >&2; exit 2; }
      resolution="$2"; shift 2
    fi
    [[ "$#" -eq 0 && ( "$resolution" == 5min || "$resolution" == 30min ) ]] || { echo 'Invalid resolution or arguments' >&2; exit 2; }
    [[ "$mode" != rebuild-reference || "$resolution" == 30min ]] || { echo 'Exact reference replay is available for 30min only; use rebuild-source for 5min' >&2; exit 2; }
    # Validate originals before expensive network or computation.
    python3 -m karakoram.setup_inputs verify-observations
    python3 -m karakoram.setup_inputs bootstrap
    python3 -m karakoram.setup_inputs acquire-static
    if [[ "$resolution" == 5min ]]; then
      python3 -m karakoram.setup_inputs acquire-static5
    fi
    # Native daily preparation still uses the original coarse mask and area for its coarse diagnostic products.
    bash workflow.sh basin --fetch-rgi
    bash workflow.sh observations
    if [[ "$resolution" == 5min ]]; then
      bash workflow.sh acquire-climate --static-only
    fi
    if [[ ! -f data/climate/era5/processed/daily_2005_2019/conversion_report.json ]]; then
      bash workflow.sh acquire-climate --hourly-only
    fi
    bash workflow.sh prepare-climate
    if [[ "$resolution" == 5min ]]; then
      bash workflow.sh basin --prepare-5min-inventory
      [[ "$mode" != setup-source ]] || exit 0
      # Do not rewrite a completed production report: its exact bytes are linked to the existing export.
      if ! python3 -c 'import json,sys,pathlib; p=pathlib.Path("results/5min/glaciers/historical/production_report.json"); sys.exit(0 if p.is_file() and json.loads(p.read_text())["status"] in ("FINE_GLACIER_PRODUCTION_COMPLETE_PROVISIONAL","FINE_GLACIER_PRODUCTION_ACCEPTED_OMISSIONS_PROVISIONAL") else 1)'; then
        [[ ! -d data/processed/5min/glacier_forcing ]] || { echo 'Existing fine export with missing/unaccepted production report; inspect before rebuilding' >&2; exit 1; }
        bash workflow.sh glaciers --resolution 5min --fetch-prepro --accept-known-omissions --prune-gdirs
      fi
      bash workflow.sh historical --resolution 5min
      exit
    fi
    bash workflow.sh glaciers --fetch-prepro --prune-gdirs --reproduce-omissions
    bash workflow.sh export --accept-omissions
    if [[ "$mode" == rebuild-reference ]]; then
      bash workflow.sh historical --resolution 30min --repeat-calibration --require-reference-match
    else
      # Retain comparison report, but distinguish independently reacquired inputs
      # from an exact-byte reference replay. Calibration selection is still checked.
      bash workflow.sh historical --resolution 30min --repeat-calibration
    fi
    ;;
  basin)
    shift
    # Acquire RGI inputs only if requested and missing; computation uses local files.
    if [[ "$#" -eq 1 && "$1" == --fetch-rgi ]]; then
      if [[ ! -d data/processed/basin ]]; then
        bash run_oggm.sh -m karakoram.setup_inputs prepare-oggm basin --download
      fi
      bash run_oggm.sh -m karakoram.basin
    else
      bash run_oggm.sh -m karakoram.basin "$@"
    fi
    ;;
  observations) shift; "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.observations "$@" ;;
  acquire-climate) shift; "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.acquire_climate "$@" ;;
  prepare-climate) shift; "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.prepare_climate "$@" ;;
  glaciers)
    shift
    if [[ "${1:-}" == --resolution && "${2:-}" == 5min ]]; then
      shift 2
      bash run_oggm.sh -m karakoram.fine_glaciers "$@"
      exit
    fi
    acquire=(); omit=(); self_test=0
    for arg in "$@"; do
      case "$arg" in
        --fetch-prepro) acquire=(--download) ;;
        --reproduce-omissions) omit=(--reproduce-omissions) ;;
        --self-test|-h|--help) self_test=1 ;;
      esac
    done
    if [[ "$self_test" -eq 0 && "${#acquire[@]}" -ne 0 ]]; then
      bash run_oggm.sh -m karakoram.setup_inputs prepare-oggm glaciers "${acquire[@]}" "${omit[@]}"
    fi
    bash run_oggm.sh -m karakoram.glaciers "$@"
    ;;
  transient) shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; bash run_oggm.sh -m karakoram.transient "$@" ;;
  transient-coupling) shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.dynamic_coupling "$@" ;;
  future-prepare) shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; bash run_oggm.sh -m karakoram.future_preparation "$@" ;;
  future-initialize)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    stage="${1:-all}"
    if [[ "$#" -gt 0 ]]; then shift; fi
    case "$stage" in
      climate) [[ "$#" -eq 0 ]]; bash run_oggm.sh -m karakoram.future_climate ;;
      glaciers) bash run_oggm.sh -m karakoram.future_terminal "$@" ;;
      cwatm) [[ "$#" -eq 0 ]]; "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.future_restart ;;
      all)
        # Independent stages, preserve successful work if one fails.
        rc=0
        bash run_oggm.sh -m karakoram.future_climate || rc=1
        bash run_oggm.sh -m karakoram.future_terminal "$@" || rc=1
        "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.future_restart || rc=1
        exit "$rc" ;;
      *) echo 'Usage: bash workflow.sh future-initialize {climate|glaciers|cwatm|all} [--jobs auto]' >&2; exit 2 ;;
    esac
    ;;
  future-forcing)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    stage="${1:-all}"
    [[ "$#" -le 1 ]] || { echo 'Usage: bash workflow.sh future-forcing {all|climate|fine|handoff|glacier-pilot}' >&2; exit 2; }
    case "$stage" in
      all)
        "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.future_forcing all
        bash run_oggm.sh -m karakoram.future_glacier_pilot ;;
      climate|fine|handoff) "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.future_forcing "$stage" ;;
      glacier-pilot) bash run_oggm.sh -m karakoram.future_glacier_pilot ;;
      *) echo 'Usage: bash workflow.sh future-forcing {all|climate|fine|handoff|glacier-pilot}' >&2; exit 2 ;;
    esac ;;
  future-project)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    stage="${1:-all}"
    if [[ "$#" -gt 0 ]]; then shift; fi
    case "$stage" in
      all) bash run_oggm.sh -m karakoram.future_projection "$@"; "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.future_projection --couple ;;
      glaciers) bash run_oggm.sh -m karakoram.future_projection "$@" ;;
      cwatm) [[ "$#" -eq 0 ]]; "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.future_projection --couple ;;
      *) echo 'Usage: bash workflow.sh future-project {all|glaciers|cwatm} [--jobs auto]' >&2; exit 2 ;;
    esac ;;
  transient-basin)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.transient_basin "$@"
    "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.transient_basin --couple
    ;;
  historical5)
    shift
    [[ "$#" -eq 0 || ( "$#" -eq 1 && "${1:-}" == --require-reference-match ) ]] || { echo 'Usage: bash workflow.sh historical5 [--require-reference-match]' >&2; exit 2; }
    mkdir -p archives results/5min
    exec 9>results/5min/.historical.lock
    flock -n 9 || { echo 'Another fine historical run is active.' >&2; exit 1; }
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.fine_historical climate
    bash run_oggm.sh -m karakoram.fine_historical export
    "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.production "$@"
    if [[ "${1:-}" == --require-reference-match ]]; then
      bash run_oggm.sh -m karakoram.visuals --resolution 5min all --format png
    fi
    ;;
  historical5-legacy)
    # Explicit v0.2.0 reproduction only; not part of normal production.
    shift
    [[ "$#" -eq 0 ]] || { echo 'Usage: bash workflow.sh historical5-legacy' >&2; exit 2; }
    mkdir -p archives results/5min
    exec 9>results/5min/.historical.lock
    flock -n 9 || { echo 'Another fine historical run is active.' >&2; exit 1; }
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.fine_historical climate
    bash run_oggm.sh -m karakoram.fine_historical export
    "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.fine_historical historical
    bash run_oggm.sh -m karakoram.fine_historical visuals
    ;;
  export) shift; bash run_oggm.sh -m karakoram.coupling "$@" ;;
  historical)
    shift; resolution=5min
    if [[ "${1:-}" == --resolution ]]; then
      [[ "$#" -ge 2 ]] || { echo 'Missing resolution' >&2; exit 2; }
      resolution="$2"; shift 2
    fi
    case "$resolution" in
      5min) bash workflow.sh historical5 "$@" ;;
      30min) "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.hydrology "$@" ;;
      *) echo 'Use 5min or 30min' >&2; exit 2 ;;
    esac ;;
  ensemble-analyze)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.ensemble_analysis "$@" ;;
  ensemble-report)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.ensemble_report "$@" ;;
  ensemble-run)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.ensemble_run "$@" ;;
  ensemble-project)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.ensemble_projection "$@" ;;
  ensemble-forcing)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.ensemble_forcing "$@" ;;
  ensemble-acquire)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.ensemble_acquisition "$@" ;;
  release-v030)
    shift; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    bash run_oggm.sh -m karakoram.release030 "$@" ;;
  release-check)
    shift
    [[ "$#" -eq 0 ]] || { echo 'Usage: bash workflow.sh release-check' >&2; exit 2; }
    bash workflow.sh test
    bash workflow.sh historical --resolution 5min --require-reference-match
    "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.production --verify-release
    ;;
  visuals)
    shift
    resolution=5min
    if [[ "${1:-}" == --resolution ]]; then
      [[ "$#" -ge 2 ]] || { echo 'Missing resolution' >&2; exit 2; }
      resolution="$2"; shift 2
    fi
    case "$resolution" in
      5min|30min)
        if [[ "$resolution" == 5min && "$#" -eq 1 && "$1" == release ]]; then
          bash run_oggm.sh -m karakoram.visuals --resolution 5min all --format png
        else
          bash run_oggm.sh -m karakoram.visuals --resolution "$resolution" "$@"
        fi ;;
      *) echo 'Use 5min or 30min' >&2; exit 2 ;;
    esac
    ;;
  diagnose)
    shift
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    if [[ "${1:-}" == --inputs-only ]]; then
      shift
      "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.input_audit "$@"
    elif [[ "${1:-}" == --validate ]]; then
      shift
      "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.final_validation "$@"
    elif [[ "${1:-}" == --refine ]]; then
      shift
      "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.refinement "$@"
    elif [[ "${1:-}" == --snow ]]; then
      shift
      "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.snow "$@"
    elif [[ "${1:-}" == --terrain ]]; then
      shift
      "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.terrain "$@"
    else
      "$MINIFORGE/envs/cwatm_env/bin/python" -m karakoram.diagnostics "$@"
    fi ;;
  test) shift; bash run_oggm.sh -m unittest discover -s tests "$@" ;;
  help|-h|--help) cat <<'EOF'
Karakoram — current Besham Qila workflow
  setup                  install and acquire/prepare historical inputs
  rebuild --plan         print the full cold-rebuild sequence (no models)
  rebuild [--jobs auto] [--budget-gb 50]
                         run all stages on a fresh or matching partial checkout
  status                 inspect stage receipt status (not a validation)
  verify [--retained]    read-only consolidated audit; optionally hash archives
  analyze [--diagnostics-archive PATH]
                         postprocess only; generate tables, diagnostics, report
  figures [catchment|historical|future|all]
                         regenerate PNGs from existing outputs (no models)
  test                   run the unit tests
  resources              inspect local compute resources
See docs/WORKFLOW.md for advanced stage commands and old-release reproduction.
EOF
    ;;
  *) echo 'Unknown command. See bash workflow.sh help and docs/WORKFLOW.md.' >&2; exit 2 ;;
esac
