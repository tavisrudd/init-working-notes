"""Converts outputs of one_surplus_cluster.py to the lines of one_surplus_cluster.txt.

usage: store.py FILE...     prints, for each file, the lines "J MODE RHO SEED LOG10N : values" (one value for each data set)
and, in mode wide, "M wide RHO SEED LOG10N : medians for the means -3, -2.5, ..., 3".
Standard library only.
"""
import sys


def convert(text):
    lines = text.splitlines()
    head = lines[0].split()                  # "# mode wide seed 1 datasets 200 rho 4.00 dx 0.020"
    mode, seed, rho = head[2], head[4], f'{float(head[8]):g}'
    values, medians = {}, {}
    for line in lines[1:]:
        part = line.split()
        if part[0] == 'data':
            values.setdefault(int(float(part[2])), []).append(part[6])
        elif part[0] == 'THETA':
            medians[int(float(part[8]))] = part[9:]
    for kind, table in (('J', values), ('M', medians)):
        for size in sorted(table):
            yield f'{kind} {mode} {rho} {seed} {size} : ' + ' '.join(table[size])


if __name__ == '__main__':
    for name in sys.argv[1:]:
        with open(name) as file:
            print(*convert(file.read()), sep='\n')
