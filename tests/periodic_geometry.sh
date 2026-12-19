#!/usr/bin/env bash
# Self-contained rhombohedral regression; no Python or external project needed.
set -eu
ROOT=$(cd "$1" && pwd)
"$ROOT/bin/test_periodic_geometry"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cd "$scratch"

cat > INSOD <<'EOF'
# Title
Rhombohedral periodic-distance regression
# a,b,c,alpha,beta,gamma
2.940716 2.940716 2.940716 60 60 60
# nsp: Number of species
2
# symbol(1:nsp): Atom symbols
Li O
# natsp0
1 1
# coords0
0 0 0
0.5 0.5 0.5
# na,nb,nc
3 3 3
# sptarget: Species to substitute
1
# nsubs
2
# newsymbol
Ti Li
# FILER
-1
# end
EOF
# Identity and reflection of one Cartesian cubic axis, expressed in the
# FCC primitive basis. This subgroup is enough to expose the distance bug;
# combsod supplies all 27 translations and constructs EQMATRIX itself.
cat > SGO <<'EOF'
FCC primitive reflection subgroup
1
1 0 0 0
0 1 0 0
0 0 1 0
2
1 1 1 0
0 0 -1 0
0 -1 0 0
0
EOF
cat > INSQS <<'EOF'
# MaxOrder
2

# Cutoff
6.0

# Weight
1.0

# omega eps_tol
10 1.0E-8

# n_top_sqs
0
EOF
"$ROOT/bin/sod_comb.sh" > comb.log 2>&1 || { cat comb.log; exit 1; }
"$ROOT/bin/sod_sqs.sh" > sqs.log 2>&1 || { cat sqs.log; exit 1; }
# All pair distances lie in three shells, including the formerly misplaced
# 5.09347 A shell. Fail if a shell is missing or an extra distance appears.
awk '
  !/^#/ && NF {
    d=$3
    if (d>2.94069 && d<2.94074) a++
    else if (d>4.15878 && d<4.15883) b++
    else if (d>5.09344 && d<5.09350) c++
    else bad=1
  }
  END {exit (bad || !a || !b || !c)}
' n02/SQS_CORRELATIONS
awk '/^# Configuration/ {rows=1} rows && $1 ~ /^[0-9]+$/ {print $1, 0}' n02/ENSEMBLE > n02/ENERGIES
printf '1000\n' > n02/TEMPERATURES
"$ROOT/bin/sod_gqs.sh" > gqs.log 2>&1 || { cat gqs.log; exit 1; }
# GQS must use the corrected matrix too, not merely get past the SQS guard.
awk '/max =/ {seen++; if ($NF != "A" || $(NF-1)<5.0934 || $(NF-1)>5.0936) bad=1}
     END {exit (bad || seen!=1)}' gqs.log
# With two occupied sites among 27, every distinct pair has probability
# 2*1/(27*26). GQS reports spins (+1/-1), so the pair mean is 1-4*x+4*P;
# Pi_1 is the point mean 1-2*x. Both finite and infinite T must agree here.
awk '/^Pi_/ {
       n++; want=($1=="Pi_1" ? 1-4/27 : 1-8/27+4/351)
       d=$3-want; if (d<0) d=-d
       if (d>1e-8) {print "Unexpected GQS correlation:", $0; bad=1}
     }
     END {exit (bad || !n)}' n02/OUTGQS
test -s n02/wc_parameters.dat
echo ok
