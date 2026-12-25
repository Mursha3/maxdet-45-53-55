# Larger determinants of matrices with entries 1 and -1

D(n) is the largest |det| of an n x n matrix with entries 1 and -1. These matrices give new lower bounds in three orders.

| n | \|det\| | old lower bound | gain |
|---|---|---|---|
| 45 | 11803187987795941461612556860247769088 | Brent, Orrick, Osborn, Zimmermann 2011 | 1.869 % |
| 53 | 3407712941989039889022618263803131346565464064 | Orrick, Solomon, Dowdeswell, Smith 2003 | 2.124 % |
| 55 | 410186270246002225336426103593500672000000000000 | Rokicki 2005 | 0.875 % |

Check them against the old values:

    python verify.py maxdet_45.txt 11586605067716613057778332690823512064
    python verify.py maxdet_53.txt 3336820778920401326051559490739795041651261440
    python verify.py maxdet_55.txt 406626375128386037259596346985070127990859366400

Integers only, no packages, a few seconds each. `construct.py` rebuilds orders 45 and 55 from the circulant rows in the note, and `check_independent.py` computes the determinants in other ways.

Note: [PDF](maxdet-45-53-55.pdf), https://doi.org/10.5281/zenodo.25624837. Also in [Leaps in Bounds](https://github.com/daniel-munro/leaps-in-bounds/pull/794). CC BY 4.0.
