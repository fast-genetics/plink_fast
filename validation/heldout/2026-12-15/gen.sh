set -eu
export OPENBLAS_NUM_THREADS=1
python3 simulate.py --n 257 --m 137 --ld .987 --spacing 723 --k 3 --fst .016 --missing .07 --seed 659018 --traits 2 --out inputs/g
python3 simulate.py --n 65 --m 53 --ld .99 --k 2 --related 0 --spectrum sequencing --missing .15 --seed 659019 --spacing 1000 --out inputs/rare
python3 simulate.py --n 4099 --m 3201 --ld .996 --k 2 --related .16 --missing .008 --fst .02 --seed 659020 --spacing 104 --traits 2 --out inputs/l
