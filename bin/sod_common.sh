#!/bin/bash
# Shared helpers for SOD wrapper scripts. Source this file; do not execute it.

# With a single help flag, print the calling wrapper's help text from stdin.
sod_show_help() {
  [[ $# -eq 1 && ( "$1" == -h || "$1" == --help ) ]] || return 1
  cat
}

sod_unexpected_arguments() {
  printf 'Error: unexpected arguments to %s. Run %s --help for usage.\n' "${0##*/}" "${0##*/}" >&2
  return 1
}

sod_require_no_arguments() {
  [[ $# -eq 0 ]] || sod_unexpected_arguments
}

# Validate the command line before symmetry setup can write project files.
# The generator still checks the selection against the actual ensemble.
sod_validate_generation_args() {
  local index selector
  case "${1:-}" in
    '') [[ $# -eq 0 ]] && return 0 ;;
    -first)
      [[ $# -eq 2 && "$2" =~ ^\+?0*[1-9][0-9]*$ ]] && return 0 ;;
    -choose)
      shift
      [[ $# -gt 0 ]] || { sod_unexpected_arguments; return 1; }
      selector=$(printf '%s' "$1" | LC_ALL=C tr '[:upper:]' '[:lower:]')
      case "$selector" in
        bestsqs|lowestenergy|highestenergy|random)
          [[ $# -eq 1 || ( $# -eq 2 && "$2" =~ ^\+?0*[1-9][0-9]*$ ) ]] && return 0 ;;
        *)
          if [[ ! "$1" =~ ^\+?[0-9]+$ ]]; then
            printf "Error: '%s' is neither a configuration index nor a known selection label.\n" "$1" >&2
            return 1
          fi
          for index in "$@"; do
            [[ "$index" =~ ^\+?0*[1-9][0-9]*$ ]] || { sod_unexpected_arguments; return 1; }
          done
          return 0 ;;
      esac ;;
  esac
  sod_unexpected_arguments
}

sod_find_project_root() {
  local dir
  dir="$(cd "${1:-$PWD}" && pwd -P)" || return 1

  while :; do
    if [ -f "$dir/INSOD" ] && [ -f "$dir/SGO" ]; then
      printf '%s\n' "$dir"
      return 0
    fi
    [ "$dir" = "/" ] && return 1
    dir="$(dirname "$dir")"
  done
}

sod_require_project_root() {
  local root
  if root="$(sod_find_project_root "${1:-$PWD}")"; then
    printf '%s\n' "$root"
    return 0
  fi
  echo "Error: could not locate SODPROJECT/ from $(pwd)." >&2
  echo "       Searched upward for a directory containing INSOD and SGO." >&2
  return 1
}

# Populate project-level symmetry files only when a consumer needs them.
sod_ensure_symmetry() {
  local project_root="${1:-$PWD}"
  if [ ! -f "$project_root/EQMATRIX" ] || [ ! -f "$project_root/supercell.cif" ] || [ ! -f "$project_root/OPERATORS" ]; then
    echo " > Preparing symmetry data with sod_sym.sh..."
    (cd "$project_root" && "$(dirname "${BASH_SOURCE[0]}")/sod_sym.sh") || return 1
  fi
}

sod_read_insod_filer() {
  local insod_path last_data_line
  insod_path="${1:-INSOD}"

  if [ ! -f "$insod_path" ]; then
    echo "Error: INSOD file not found: $insod_path" >&2
    return 1
  fi

  last_data_line="$(
    awk '
      {
        line = $0
        sub(/^[[:space:]]+/, "", line)
        sub(/[[:space:]]+$/, "", line)
        if (line != "" && substr(line, 1, 1) != "#") last = line
      }
      END {
        if (last == "") exit 1
        print last
      }
    ' "$insod_path"
  )" || {
    echo "Error: could not locate FILER line in $insod_path" >&2
    return 1
  }

  if [[ ! "$last_data_line" =~ ^-?[0-9]+$ ]]; then
    echo "Error: could not parse FILER from INSOD tail line: $last_data_line" >&2
    return 1
  fi

  printf '%s\n' "$last_data_line"
}

sod_parse_model_args() {
  SOD_MODEL_ARGS=()

  while [[ $# -gt 0 ]]; do
    case "$1" in
      -model)
        if [[ $# -lt 2 || -z "$2" || "$2" == -* ]]; then
          echo "Error: -model requires a filename argument." >&2
          return 1
        fi
        SOD_MODEL_ARGS+=("-model" "$2")
        shift 2
        ;;
      *)
        echo "Error: unexpected argument: $1" >&2
        return 1
        ;;
    esac
  done
}

sod_find_enclosing_level_name() {
  local root dir base
  root="$(cd "$1" && pwd -P)" || return 1
  dir="$(cd "${2:-$PWD}" && pwd -P)" || return 1

  while [ "$dir" != "$root" ] && [ "$dir" != "/" ]; do
    base="$(basename "$dir")"
    if [[ "$base" =~ ^n[0-9]+(_[0-9]+)*$ ]]; then
      printf '%s\n' "$base"
      return 0
    fi
    dir="$(dirname "$dir")"
  done
  return 1
}

sod_find_ancestor_with_file() {
  local root dir filename
  root="$(cd "$1" && pwd -P)" || return 1
  dir="$(cd "${2:-$PWD}" && pwd -P)" || return 1
  filename="$3"

  while [ "$dir" != "/" ]; do
    if [ -f "$dir/$filename" ]; then
      printf '%s\n' "$dir"
      return 0
    fi
    [ "$dir" = "$root" ] && return 1
    dir="$(dirname "$dir")"
  done
  return 1
}

sod_level_dir_by_number() {
  local root level d name digits
  root="$1"
  level="$2"

  for d in "$root"/n*/; do
    [ -d "$d" ] || continue
    name="$(basename "${d%/}")"
    if [[ "$name" =~ ^n0*([0-9]+)$ ]]; then
      digits="${BASH_REMATCH[1]}"
      if [ "$((10#$digits))" -eq "$level" ]; then
        printf '%s\n' "$name"
        return 0
      fi
    fi
  done
  return 1
}

# Read the configuration count from the first line of a version 3 ENSEMBLE.
#
# Exit status: 0 with the count on stdout; 2 if the file is missing or is not
# a version 3 ENSEMBLE. Version 2 files are no longer supported; regenerate
# them with sod_comb.sh or sod_random.sh.
sod_ensemble_config_count() {
  local ensemble_path count
  ensemble_path="$1"

  if [ ! -f "$ensemble_path" ]; then
    echo "Error: ENSEMBLE file not found: $ensemble_path" >&2
    return 2
  fi

  # Line 1 of a v3 ENSEMBLE is "<type> ensemble[ (T K)]: N configurations; ...",
  # so the count is the integer token immediately before "configurations".
  count="$(
    awk '
      /^[[:space:]]*$/ { next }
      {
        if ($1 !~ /^#/) {
          for (i = 2; i <= NF; i++) {
            if ($i ~ /^configurations[;:]?$/ && $(i-1) ~ /^[0-9]+$/) {
              print $(i-1)
              break
            }
          }
        }
        exit
      }
    ' "$ensemble_path"
  )"
  if [[ ! "$count" =~ ^[0-9]+$ ]] || [ "$count" -lt 1 ]; then
    echo "Error: $ensemble_path is not a version 3 ENSEMBLE." >&2
    echo "       Expected a first line such as" >&2
    echo "       'Enumerated ensemble: 71 configurations; sum_degeneracies = 4096'." >&2
    echo "       Version 2 ENSEMBLE files are no longer supported; regenerate the" >&2
    echo "       level with sod_comb.sh or sod_random.sh." >&2
    return 2
  fi
  printf '%s\n' "$count"
}

# Does level_dir hold output_name for every configuration 1..N of its ENSEMBLE?
#
# Exit status: 0 complete; 1 incomplete (missing, duplicated or out-of-range
# cYY indices); 2 the ENSEMBLE could not be read. Sets
# SOD_ENSEMBLE_CONFIG_COUNT and SOD_COMPLETE_OUTPUT_COUNT for statuses 0 and 1.
sod_level_outputs_complete() {
  local level_dir output_name expected dir name digits index available invalid
  local -A present=()
  level_dir="$1"
  output_name="$2"

  expected="$(sod_ensemble_config_count "$level_dir/ENSEMBLE")" || return 2
  available=0
  invalid=0
  for dir in "$level_dir"/c[0-9]*/; do
    [ -d "$dir" ] || continue
    name="$(basename "${dir%/}")"
    digits="${name#c}"
    # Only all-digit cYY names are configuration directories, matching
    # pysod.paths.config_dirs(); c001_backup and the like are not.
    [[ "$digits" =~ ^[0-9]+$ ]] || continue
    [ -f "$dir/$output_name" ] || continue
    index="$((10#$digits))"
    if [ "$index" -lt 1 ] || [ "$index" -gt "$expected" ] || [ -n "${present[$index]+x}" ]; then
      invalid=1
    else
      present[$index]=1
      available=$((available+1))
    fi
  done

  SOD_ENSEMBLE_CONFIG_COUNT="$expected"
  SOD_COMPLETE_OUTPUT_COUNT="$available"
  [ "$available" -eq "$expected" ] && [ "$invalid" -eq 0 ]
}

# Print the cYY configuration directory names of a level directory (default: the
# current directory), one per line, in numeric index order. Only all-digit cYY
# names qualify, matching pysod.paths.config_dirs(); c001_backup, cSGO and the like
# are skipped. Names are printed bare, without the leading directory, so callers
# compose the path they need.
sod_config_dirs_in_order() {
  local base dir name digits
  base="${1:-.}"
  for dir in "${base%/}"/c[0-9]*/; do
    [ -d "$dir" ] || continue
    name="${dir%/}"
    name="${name##*/}"
    digits="${name#c}"
    [[ "$digits" =~ ^[0-9]+$ ]] || continue
    printf '%d\t%s\n' "$((10#$digits))" "$name"
  done | sort -n -k1,1 | cut -f2
}

# Collect a level beside its destination so a failed extraction keeps the
# previous ENERGIES table and readers only see a complete replacement.
sod_collect_energy_level() (
  local level="$1" output="$2" extract="$3"
  local table="$level/ENERGIES" staged config dir energy missing=0
  if [ -d "$table" ]; then
    echo "Error: $table is a directory." >&2
    exit 1
  fi
  staged=$(mktemp "$table.XXXXXX") || exit 1
  trap 'rm -f -- "$staged"' EXIT
  while IFS= read -r config; do
    dir="$level/$config/"
    energy=''
    if [ -f "$dir$output" ]; then
      energy=$(LC_ALL=C "$extract" "$dir") || exit 1
    fi
    if [[ "$energy" =~ ^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eEdD][+-]?[0-9]+)?$ ]]; then
      printf '%d  %s\n' "$((10#${config#c}))" "$energy" >> "$staged" || exit 1
    else
      missing=$((missing + 1))
    fi
  done < <(sod_config_dirs_in_order "$level")
  if [ ! -s "$staged" ]; then
    echo "Error: no energies extracted for $table. Any existing table was preserved." >&2
    exit 1
  fi
  if [ "$missing" -gt 0 ]; then
    echo "Warning: missing energies for $missing configuration(s) in $level." >&2
  fi
  mv -f -- "$staged" "$table"
)

sod_collect_energies() (
  local output="$1" extract="$2" project level status=0
  project=$(sod_require_project_root "$PWD") || exit 1
  if level=$(sod_find_enclosing_level_name "$project" "$PWD"); then
    sod_collect_energy_level "$project/$level" "$output" "$extract"
    exit "$?"
  fi
  shopt -s nullglob
  local levels=("$project"/n[0-9]*/)
  if [ "${#levels[@]}" -eq 0 ]; then
    echo "Error: no nXX/ folders found in $project." >&2
    exit 1
  fi
  for level in "${levels[@]}"; do
    sod_collect_energy_level "${level%/}" "$output" "$extract" || status=1
  done
  exit "$status"
)

# Put the pysod package where the interpreter will find it.
#
# Order matters and is deliberate: the source tree beside this script wins,
# then an installed tree (make install put bin/*.sh in PREFIX/bin), and only
# then a pysod the interpreter can already import -- a pip install, or a
# notebook's environment. Running a wrapper out of a git clone must use that
# clone's code even when a release is pip-installed beside it, for the same
# reason `pysod.run` prefers the bin/ beside itself.
#
# PYTHONPATH gets the directory *containing* pysod, so the tools run as package
# modules and nothing has to manipulate sys.path from inside. It is exported
# only when a directory was found; a pip-installed package needs no help and
# would be shadowed by an empty entry.
#
# Usage: sod_locate_pysod "$PY" "$SCRIPT_DIR" || exit 1
sod_locate_pysod() {
  local py="$1" script_dir="$2" candidate
  for candidate in "${script_dir}/.." "${script_dir}/../lib/sod"; do
    if [ -f "$candidate/pysod/__init__.py" ]; then
      PYTHONPATH="$(cd "$candidate" && pwd)${PYTHONPATH:+:$PYTHONPATH}"
      export PYTHONPATH
      return 0
    fi
  done
  if [ -n "$py" ] && "$py" -c 'import pysod' >/dev/null 2>&1; then
    return 0                      # installed in the interpreter; nothing to add
  fi
  echo "Error: could not locate the pysod package." >&2
  echo "       Looked for ../pysod/ (source tree) and ../lib/sod/pysod/" >&2
  echo "       (installed) relative to ${script_dir}, and tried importing it" >&2
  echo "       with ${py:-the interpreter}." >&2
  echo "       Install it with: \$SOD_PYTHON -m pip install \"<sod>[mace]\"" >&2
  return 1
}

# Record the inputs that are present before regeneration. A missing file is
# normal in older projects and release examples with pre-computed energies.
sod_energy_input_checksums() (
  set -o pipefail
  local level="$1" project="$2" checksum
  cd "$level" || exit 1
  if [ -f ENSEMBLE ]; then
    cksum ./ENSEMBLE || exit 1
  fi
  if [ -n "$project" ] && [ -f "$project/supercell.cif" ]; then
    checksum=$(cksum < "$project/supercell.cif") || exit 1
    printf '%s  project/supercell.cif\n' "$checksum"
  fi
  find . -mindepth 2 -maxdepth 2 -type f -path './c[0-9]*/*' \( \
    -name configuration.cif -o -name POSCAR -o -name INCAR -o -name input.gin \
    -o -name conf.data -o -name in.lammps -o -name castep.cell -o -name pw.in \
    \) -exec cksum {} + |
    awk 'split($3, path, "/") == 3 && path[1] == "." && path[2] ~ /^c[0-9]+$/'
)

sod_record_energy_inputs() {
  local project="$1" level record energy_checksum header saved_header staged
  shift
  for level in "$@"; do
    [ -f "$level/ENERGIES" ] || continue
    record="$level/.sod-energy-inputs"
    energy_checksum=$(cksum < "$level/ENERGIES") || return 1
    header="# sod-energy-inputs-v1 $energy_checksum"
    # Keep the baseline for the same table across repeated regeneration.
    if [ -f "$record" ] && IFS= read -r saved_header < "$record" &&
       [ "$saved_header" = "$header" ]; then
      continue
    fi
    staged=$(mktemp "$record.XXXXXX") || return 1
    if ! { printf '%s\n' "$header" && sod_energy_input_checksums "$level" "$project"; } > "$staged" ||
       ! mv -f "$staged" "$record"; then
      rm -f "$staged"
      echo "Error: could not record the inputs for $level/ENERGIES." >&2
      return 1
    fi
  done
}

sod_check_energy_inputs() {
  local project="$1" level="$2" record energy_checksum header changed
  sod_check_vasp_energy_inputs "$level" || return 1
  record="$level/.sod-energy-inputs"
  [ -f "$record" ] && [ -f "$level/ENERGIES" ] || return 0
  IFS= read -r header < "$record" || return 1
  energy_checksum=$(cksum < "$level/ENERGIES") || return 1
  [ "$header" = "# sod-energy-inputs-v1 $energy_checksum" ] || return 0
  changed=$(
    set -o pipefail
    sod_energy_input_checksums "$level" "$project" |
      awk '
        FILENAME != "-" { if (FNR > 1) original[$3] = $1 " " $2; next }
        $3 in original && original[$3] == $1 " " $2 { delete original[$3] }
        END { for (path in original) print path }
      ' "$record" - | LC_ALL=C sort
  ) || {
    echo "Error: could not check the inputs for $level/ENERGIES." >&2
    return 1
  }
  if [ -n "$changed" ]; then
    printf 'Error: %s/ENERGIES may be stale because an input changed or disappeared: %s\n' \
      "$level" "${changed%%$'\n'*}" >&2
    echo 'Recalculate the affected configurations and replace ENERGIES before running statistics.' >&2
    return 1
  fi
}

# A run fingerprint includes the configuration mapping and VASP inputs in
# the run directory. Record absent optional files too.
sod_vasp_inputs() (
  set -o pipefail
  cd "$1" || exit 1
  [ -f POSCAR ] && [ -f ../ENSEMBLE ] || exit 1
  {
    for input in ../ENSEMBLE POSCAR INCAR POTCAR KPOINTS; do
      if [ -f "$input" ]; then
        cksum "$input" || exit 1
      else
        printf 'missing %s\n' "$input"
      fi
    done
  } | cksum
)

sod_run_vasp_job() (
  local before after previous='' output record=.sod-vasp-run staged='' lock=.sod-vasp-lock
  local -a vasp_command
  if ! mkdir "$lock"; then
    echo "A VASP run is already recorded as active in $PWD." >&2
    exit 1
  fi
  trap '[ -z "$staged" ] || rm -f "$staged"; rmdir "$lock"' EXIT
  before=$(sod_vasp_inputs .) || exit 1
  if [ -f OUTCAR ]; then
    previous=$(cksum < OUTCAR) || exit 1
  fi
  staged=$(mktemp "$record.XXXXXX") || exit 1
  printf 'pending\n' > "$staged" && mv -f "$staged" "$record" || exit 1
  read -r -a vasp_command <<< "${SOD_VASP:-vasp}"
  "${vasp_command[@]}" || exit 1
  after=$(sod_vasp_inputs .) || exit 1
  [ "$before" = "$after" ] || { echo 'VASP inputs changed during the run.' >&2; exit 1; }
  output=$(cksum < OUTCAR) || exit 1
  if [ "$output" = "$previous" ] && [ ! OUTCAR -nt "$record" ]; then
    echo 'VASP left OUTCAR byte-for-byte unchanged. A new output could not be verified.' >&2
    exit 1
  fi
  printf 'complete %s %s\n' "$before" "$output" > "$staged" &&
    mv -f "$staged" "$record"
)

# Run the Fortran generator once. The temporary job list contains only
# configurations from this invocation, even if older directories exist.
sod_generate_inputs() (
  local filer="$1" ensemble_dir="$2" jobs='' staged=''
  shift 2
  case "$filer" in
    -1|0)
      SOD_ENSEMBLE_DIR="$ensemble_dir" SOD_JOB_LIST="" genersod "$@"
      exit "$?"
      ;;
    1|2|11|12|13) ;;
    *) echo "Error: unknown FILER value $filer." >&2; exit 1 ;;
  esac

  trap '[ -z "$jobs" ] || rm -f -- "$jobs"; [ -z "$staged" ] || rm -f -- "$staged"' EXIT
  jobs=$(mktemp "${TMPDIR:-/tmp}/sod-jobs.XXXXXX") || exit 1
  SOD_ENSEMBLE_DIR="$ensemble_dir" SOD_JOB_LIST="$jobs" genersod "$@" || exit 1
  if [ ! -s "$jobs" ]; then
    echo "Error: no configurations were generated for job_sender." >&2
    exit 1
  fi
  if [ -d job_sender ]; then
    echo "Error: job_sender is a directory." >&2
    exit 1
  fi
  staged=$(mktemp ./job_sender.XXXXXX) || exit 1
  sod_render_job_sender "$filer" "$jobs" > "$staged" &&
    chmod +rx "$staged" &&
    mv -f -- "$staged" job_sender
)

sod_render_job_sender() {
  local filer="$1" jobs="$2"
  printf '#!/bin/bash\n' || return 1
  if [ "$filer" -eq 11 ]; then
    declare -f sod_vasp_inputs sod_run_vasp_job || return 1
  fi
  printf 'filer=%s\n' "$filer" || return 1
  cat <<'SCRIPT' || return 1
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1

run_calculator() {
  case "$filer" in
    1) ${SOD_GULP:-gulp} < input.gin > output.gout ;;
    2) ${SOD_LAMMPS:-lmp} < in.lammps > out.lammps ;;
    11) sod_run_vasp_job ;;
    12) [ -f castep.cell ] && ${SOD_CASTEP:-castep} castep ;;
    13) ${SOD_QE:-pw.x} < pw.in > pw.out ;;
  esac
}

status=0
while IFS= read -r dir <&3; do
  printf ' > Calculating: %s\n' "$dir"
  if ! (cd "$dir" && run_calculator 3<&-); then
    printf 'Error: calculator job failed in %s\n' "$dir" >&2
    status=1
  fi
done 3<<'SOD_JOB_DIRECTORIES'
SCRIPT
  awk '!seen[$0]++' "$jobs" || return 1
  printf 'SOD_JOB_DIRECTORIES\nexit "$status"\n'
}

# Check the recorded inputs of tracked rows after collection, even when
# OUTCAR itself has since been archived.
sod_check_vasp_energy_inputs() {
  local level="$1" marker index config crc bytes extra actual
  [ -f "$level/ENERGIES" ] || return 0
  while read -r marker index config crc bytes extra; do
    if [[ ! "$index" =~ ^[0-9]+$ || ! "$config" =~ ^c[0-9]+$ ||
          ! "$crc" =~ ^[0-9]+$ || ! "$bytes" =~ ^[0-9]+$ || -n "$extra" ]]; then
      echo "Error: invalid VASP provenance in $level/ENERGIES." >&2
      return 1
    fi
    actual=$(sod_vasp_inputs "$level/$config") || actual=''
    if [ "$actual" != "$crc $bytes" ]; then
      printf 'Error: %s/ENERGIES row %s differs from the recorded VASP inputs in %s. Recalculate and collect it again.\n' \
        "$level" "$index" "$config" >&2
      return 1
    fi
  done < <(awk '/^# sod-vasp-v1 / {print substr($0,3)}' "$level/ENERGIES")
}
