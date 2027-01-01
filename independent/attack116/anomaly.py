"""tr R^4 coefficient of the composite U(1) anomaly in units of a spin-1/2 field. Usage: python anomaly.py"""
from fractions import Fraction as F
# A-hat contains tr R^4/5760, tr e^R contains tr R^4/24 (same (2 pi)^4); vector-spinor: A-hat*(tr e^R - 1) in d=8
g=8+F(1,24)/F(1,5760)-1
print('gravitino',g,' minus dilatino, plus l gaugini:',g-1,'+ l;  l=2,10,18 ->',[(g-1+l)/2 for l in (2,10,18)])
