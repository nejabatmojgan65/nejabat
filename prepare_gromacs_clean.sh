#!/usr/bin/env bash
# Prepare a solvated GROMACS system from a protein, optionally with a ligand. By Dr Mojgan Nejabat in Mashhad University of Medical Sciences, 
# Usage examples:
#   bash prepare_gromacs_clean.sh --no-ligand
#   bash prepare_gromacs_clean.sh --with-ligand --protein protein.pdb --ligand-itp ligand.itp --ligand-gro ligand.gro --ff amber99sb-ildn 

set -euo pipefail

# -----------------------------
# Defaults and command-line options
# -----------------------------
GMX="${GMX:-gmx}"
PROTEIN_PDB="${PROTEIN_PDB:-protein.pdb}"
LIGAND_ITP="${LIGAND_ITP:-ligand.itp}"
LIGAND_GRO="${LIGAND_GRO:-ligand.gro}"
LIGAND_NAME="${LIGAND_NAME:-LIG}"
FORCE_FIELD="${FORCE_FIELD:-charmm27}"
WATER_MODEL="${WATER_MODEL:-tip3p}"
SOLVENT_GROUP="${SOLVENT_GROUP:-SOL}"
BOX_DISTANCE="${BOX_DISTANCE:-1.0}"
ION_CONC="${ION_CONC:-0.15}"
N_STEPS="${N_STEPS:-50000}"

# Auto-detect ligand files unless the user explicitly selects a mode.
if [[ -n "${WITH_LIGAND:-}" ]]; then
    WITH_LIGAND="$WITH_LIGAND"
elif [[ -f "$LIGAND_ITP" && -f "$LIGAND_GRO" ]]; then
    WITH_LIGAND=1
else
    WITH_LIGAND=0
fi

usage() {
    cat <<EOF
Usage: $0 [--with-ligand|--no-ligand] [--ff FORCE_FIELD] [options]

Options:
  --with-ligand             Require and include ligand.itp and ligand.gro.
  --no-ligand               Prepare an apo protein system.
  -ff, --ff, --force-field FORCE_FIELD
                            GROMACS force field name or local .ff directory (default: $FORCE_FIELD).
  --protein FILE            Protein PDB input (default: $PROTEIN_PDB).
  --ligand-itp FILE         Ligand topology (default: $LIGAND_ITP).
  --ligand-gro FILE         Ligand coordinates (default: $LIGAND_GRO).
  --ligand-name NAME        Ligand molecule/residue name (default: $LIGAND_NAME).
  -h, --help                Show this help.

The mode is auto-detected when neither mode flag is supplied.
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --with-ligand) WITH_LIGAND=1 ;;
        -ff|--ff|--force-field) [[ $# -ge 2 && -n "$2" ]] || { echo "ERROR: $1 needs a force field name or directory" >&2; exit 2; }; FORCE_FIELD="$2"; shift ;;
        --no-ligand) WITH_LIGAND=0 ;;
        --protein) [[ $# -ge 2 ]] || { echo "ERROR: --protein needs a file" >&2; exit 2; }; PROTEIN_PDB="$2"; shift ;;
        --ligand-itp) [[ $# -ge 2 ]] || { echo "ERROR: --ligand-itp needs a file" >&2; exit 2; }; LIGAND_ITP="$2"; shift ;;
        --ligand-gro) [[ $# -ge 2 ]] || { echo "ERROR: --ligand-gro needs a file" >&2; exit 2; }; LIGAND_GRO="$2"; shift ;;
        --ligand-name) [[ $# -ge 2 ]] || { echo "ERROR: --ligand-name needs a name" >&2; exit 2; }; LIGAND_NAME="$2"; shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
    shift
done

command -v "$GMX" >/dev/null 2>&1 || { echo "ERROR: GROMACS command not found: $GMX" >&2; exit 1; }
command -v python3 >/dev/null 2>&1 || { echo "ERROR: python3 is required to build GRO/index files" >&2; exit 1; }
[[ -f "$PROTEIN_PDB" ]] || { echo "ERROR: Missing protein structure: $PROTEIN_PDB" >&2; exit 1; }
if (( WITH_LIGAND )); then
    [[ -f "$LIGAND_ITP" ]] || { echo "ERROR: Missing ligand topology: $LIGAND_ITP" >&2; exit 1; }
    [[ -f "$LIGAND_GRO" ]] || { echo "ERROR: Missing ligand coordinates: $LIGAND_GRO" >&2; exit 1; }
fi

# -----------------------------
# 1. Build protein topology
# -----------------------------
"$GMX" pdb2gmx -f "$PROTEIN_PDB" -o protein_processed.gro -p topol.top \
    -ff "$FORCE_FIELD" -water "$WATER_MODEL" -ignh

PROTEIN_ATOMS=$(python3 - <<'PY'
from pathlib import Path
lines = Path("protein_processed.gro").read_text().splitlines()
print(int(lines[1].strip()))
PY
)
INPUT_GRO="protein_processed.gro"

# -----------------------------
# 2. Optionally merge ligand coordinates and topology
# -----------------------------
if (( WITH_LIGAND )); then
    LIGAND_ATOMS=$(python3 - "$LIGAND_GRO" <<'PY'
from pathlib import Path
import sys
lines = Path(sys.argv[1]).read_text().splitlines()
print(int(lines[1].strip()))
PY
)
    python3 - "$LIGAND_GRO" <<'PY'
from pathlib import Path
import sys
protein = Path("protein_processed.gro").read_text().splitlines()
ligand = Path(sys.argv[1]).read_text().splitlines()
pa, la = int(protein[1].strip()), int(ligand[1].strip())
if len(protein) < pa + 3 or len(ligand) < la + 3:
    raise SystemExit("ERROR: Invalid GRO file: atom count does not match records")
Path("complex.gro").write_text("Protein-ligand complex\n{}\n{}\n{}\n".format(
    pa + la, "\n".join(protein[2:2 + pa]), "\n".join(ligand[2:2 + la])))
PY
    # Include the ITP once after forcefield.itp, and add one ligand molecule.
    python3 - "$LIGAND_ITP" "$LIGAND_NAME" <<'PY'
from pathlib import Path
import sys
itp, ligand_name = sys.argv[1:]
top = Path("topol.top").read_text().splitlines()
include = f'#include "{itp}"'
top = [line for line in top if line.strip() != include]
forcefield = next((i for i, line in enumerate(top)
                   if line.lstrip().startswith("#include") and "forcefield.itp" in line), None)
if forcefield is None:
    raise SystemExit("ERROR: forcefield.itp include not found in topol.top")
top.insert(forcefield + 1, include)
molecules = next((i for i, line in enumerate(top)
                  if line.strip().lower() == "[ molecules ]"), None)
if molecules is None:
    raise SystemExit("ERROR: [ molecules ] section not found in topol.top")
# Insert before SOL/solvent entries; this keeps the molecule table valid.
insert = len(top)
for i in range(molecules + 1, len(top)):
    fields = top[i].split()
    if fields and not fields[0].startswith(";") and fields[0].upper() in {"SOL", "WAT", "TIP3"}:
        insert = i
        break
if not any(line.split() and line.split()[0] == ligand_name for line in top[molecules + 1:insert]):
    top.insert(insert, f"{ligand_name:<20} 1")
Path("topol.top").write_text("\n".join(top) + "\n")
PY
    INPUT_GRO="complex.gro"
else
    LIGAND_ATOMS=0
fi

# -----------------------------
# 3. Box, solvate, and make ion-input TPR
# -----------------------------
"$GMX" editconf -f "$INPUT_GRO" -o boxed.gro -bt dodecahedron -d "$BOX_DISTANCE" -c
"$GMX" solvate -cp boxed.gro -cs spc216.gro -p topol.top -o solvated.gro

cat > ions.mdp <<'EOF'
integrator      = steep
emtol           = 1000.0
emstep          = 0.01
nsteps          = 50000
cutoff-scheme   = Verlet
nstlist         = 10
coulombtype     = PME
vdwtype         = cutoff
vdw-modifier    = force-switch
DispCorr        = no
rlist           = 1.2
rcoulomb        = 1.2
rvdw-switch     = 1.0
rvdw            = 1.2
pbc             = xyz
EOF

# Build stable groups from the known protein/ligand atom ranges. The remaining
# atoms are solvent and ions; genion preserves their atom numbering.
python3 - "$WITH_LIGAND" "$PROTEIN_ATOMS" "$LIGAND_ATOMS" <<'PY'
from pathlib import Path
import sys
with_ligand, protein_n, ligand_n = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
lines = Path("solvated.gro").read_text().splitlines()
n = int(lines[1].strip())
if len(lines) < n + 3:
    raise SystemExit("ERROR: Invalid solvated GRO file")
all_atoms = list(range(1, n + 1))
protein = list(range(1, protein_n + 1))
if with_ligand:
    ligand = list(range(protein_n + 1, protein_n + ligand_n + 1))
    solute = protein + ligand
    groups = [("Protein", protein), ("LIG", ligand), ("Protein_LIG", solute)]
else:
    solute = protein
    groups = [("Protein", protein)]
non_protein = [a for a in all_atoms if a not in solute]
groups.append(("Water_and_ions", non_protein))
groups.append(("Non-Protein", non_protein))
with Path("index.ndx").open("w") as f:
    for name, atoms in groups:
        f.write(f"[ {name} ]\n")
        for i in range(0, len(atoms), 15):
            f.write(" ".join(map(str, atoms[i:i+15])) + "\n")
PY

"$GMX" grompp -f ions.mdp -c solvated.gro -p topol.top -n index.ndx -o ions.tpr -maxwarn 100
printf '%s\n' "$SOLVENT_GROUP" | "$GMX" genion -s ions.tpr -o solvated_ions.gro -p topol.top \
    -pname NA -nname CL -neutral -conc "$ION_CONC"

# Rebuild index groups after genion because solvent replacement can change atom numbering.
python3 - "$WITH_LIGAND" "$PROTEIN_ATOMS" "$LIGAND_ATOMS" <<'PY'
from pathlib import Path
import sys
with_ligand, protein_n, ligand_n = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
lines = Path("solvated_ions.gro").read_text().splitlines()
n = int(lines[1].strip())
if len(lines) < n + 3:
    raise SystemExit("ERROR: Invalid ionized GRO file")
protein = list(range(1, protein_n + 1))
if with_ligand:
    ligand = list(range(protein_n + 1, protein_n + ligand_n + 1))
    solute = protein + ligand
    groups = [("Protein", protein), ("LIG", ligand), ("Protein_LIG", solute)]
else:
    solute = protein
    groups = [("Protein", protein)]
remaining = [a for a in range(1, n + 1) if a not in set(solute)]
groups.extend([("Water_and_ions", remaining), ("Non-Protein", remaining)])
with Path("index.ndx").open("w") as f:
    for name, atoms in groups:
        f.write(f"[ {name} ]\n")
        for i in range(0, len(atoms), 15):
            f.write(" ".join(map(str, atoms[i:i+15])) + "\n")
PY

# -----------------------------
# 4. Final minimization template
# -----------------------------
if (( WITH_LIGAND )); then
    TC_GROUPS="Protein_LIG Water_and_ions"
else
    TC_GROUPS="Protein Non-Protein"
fi
# Keep temperature-coupling parameters aligned with the two groups above.
TC_REF_T="300 300"
TC_TAU_T="0.1 0.1"
cat > minimization.mdp <<EOF
integrator      = steep
nsteps          = $N_STEPS
emtol           = 1000.0
emstep         = 0.01
cutoff-scheme   = Verlet
nstlist         = 10
coulombtype     = PME
vdwtype         = cutoff
vdw-modifier    = force-switch
DispCorr        = no
rlist           = 1.2
rcoulomb        = 1.2
rvdw-switch     = 1.0
rvdw            = 1.2
pbc             = xyz
; Use the same groups in NVT/NPT/production templates if temperature coupling is added.
tc-grps         = $TC_GROUPS
ref-t           = $TC_REF_T
tau-t           = $TC_TAU_T
EOF

# Generate equilibration and production MDP files for the selected index groups.
cat > nvt.mdp <<EOF
define                  = -DPOSRES
integrator              = md
nsteps                  = 25000
dt                      = 0.002
; Output control
nstxout-compressed      = 500
nstlog                  = 500
nstenergy               = 500
; Bonds
continuation            = no
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
; Neighbor searching
cutoff-scheme           = Verlet
nstlist                 = 10
pbc                     = xyz
rlist                   = 1.2
; Van der Waals
vdwtype                 = cutoff
vdw-modifier            = force-switch
rvdw                    = 1.2
rvdw-switch             = 1.0
DispCorr                = no
; Electrostatics
coulombtype             = PME
rcoulomb                = 1.2
; Ewald
pme_order               = 4
fourierspacing          = 0.16
; Temperature coupling
tcoupl                  = V-rescale
tc-grps                 = Protein_LIG Water_and_ions
tau_t                   = 0.1     0.1
ref_t                   = 300 300
; Pressure coupling
pcoupl                  = no
; Velocity generation
gen_vel                 = yes
gen_temp                = 300
gen_seed                = -1
EOF

cat > npt.mdp <<EOF
define                  = -DPOSRES
integrator              = md
nsteps                  = 25000
dt                      = 0.002
; Output control
nstxout-compressed      = 500
nstlog                  = 500
nstenergy               = 500
; Bonds
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
; Neighbor searching
cutoff-scheme           = Verlet
pbc                     = xyz
nstlist                 = 20
rlist                   = 1.2
; Van der Waals
vdw-modifier            = force-switch
vdwtype                 = cutoff
rvdw-switch             = 1.0
rvdw                    = 1.2
DispCorr                = no
; Electrostatics
coulombtype             = PME
rcoulomb                = 1.2
; Ewald
pme_order               = 4
fourierspacing          = 0.16
; Temperature coupling
tcoupl                  = V-rescale
tc-grps                 = Protein_LIG Water_and_ions
tau_t                   = 0.1     0.1
ref_t                   = 300 300
; Pressure coupling
pcoupl                  = C-rescale
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1
compressibility         = 4.5e-5
refcoord_scaling        = com
; Velocity generation
gen_vel                 = no
EOF

cat > md.mdp <<EOF
integrator              = md
nsteps                  = 50000000
dt                      = 0.002

nstenergy               = 10000      ; save energies every 10.0 ps
nstlog                  = 10000      ; update log file every 10.0 ps
nstxout-compressed      = 10000      ; save coordinates every 10 ps
compressed-x-grps       = System

; Bonds
continuation            = yes
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4

; NEIGHBOR SEARCHING PARAMETERS
cutoff-scheme           = Verlet
rlist                   = 1.2
nstlist                 = 20
pbc                     = xyz
; Van der Waals OPTIONS
vdwtype                 = cutoff
vdw-modifier            = force-switch
rvdw                    = 1.2
rvdw-switch             = 1.0
DispCorr                = no
; ELECTROSTATICS OPTIONS
coulombtype             = PME
rcoulomb                = 1.2
; Ewald parameters
pme_order               = 4
fourierspacing          = 0.16
; Temperature coupling
tcoupl                  = V-rescale
tc-grps                 = Protein_LIG Water_and_ions
tau_t                   = 0.1     0.1
ref_t                   = 300 300
; Pressure coupling
pcoupl                  = Parrinello-Rahman
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = 1
compressibility         = 4.5e-5
; Velocity generation
gen_vel                 = no
EOF

"$GMX" grompp -f minimization.mdp -c solvated_ions.gro -p topol.top -n index.ndx -o em.tpr -maxwarn 100
"$GMX" mdrun -deffnm em
"$GMX" grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr -maxwarn 100
"$GMX" mdrun -deffnm nvt
"$GMX" grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -n index.ndx -o npt.tpr -maxwarn 100
"$GMX" mdrun -deffnm npt

 echo "Preparation complete: mode=$([[ $WITH_LIGAND -eq 1 ]] && echo protein-ligand || echo protein-only)"
 echo "Outputs: topol.top, solvated_ions.gro, index.ndx, minimization.mdp, nvt.mdp, npt.mdp, md.mdp, em/nvt/npt TPR/TRR/GRO"
 echo "Production suggestion: $GMX grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr -maxwarn 100"
 echo "Then run: $GMX mdrun -deffnm md"
