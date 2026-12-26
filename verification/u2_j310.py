"""Check all four sign inequalities in each of the nine boxes for J=3,...,10."""
from pathlib import Path
import json
from u2_cert import verify

def domains(J):
    return {
        'A': (('0','1/100000',str(J),'96'),15),
        'B': (('0','1/96','0','10'),17),
        'C': (('0','1/256','0','1/10'),17),
        'D0': (('0','1/150000','1/256','1/128'),13),
        'D1': (('0','1/100000','1/128','1/64'),13),
        'D2': (('0','1/100000','1/64','1/32'),13),
        'D3': (('0','1/100000','1/32','1/16'),13),
        'D4': (('0','1/100000','1/16','1/4'),13),
        'D5': (('0','1/100000','1/4','1'),13),
    }

if __name__=='__main__':
    cert = json.loads(Path(__file__).with_suffix('.json').read_text(encoding='utf-8'))
    for J in range(3,11):
        group = cert[str(J)]
        for label,(box,n) in domains(J).items():
            row = group[label]
            stats = verify(J,label[0],box,row,n)
            print(J,label,len(row),n,stats,'positive',flush=True)

