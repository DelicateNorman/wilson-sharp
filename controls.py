"""Adverse examples and rational checks of the analytical margins."""
from fractions import Fraction as F
from copy import deepcopy
import json
from pathlib import Path
from certify import inputs,bound

assert __debug__

def reject(fn,why):
    try:
        fn()
    except ValueError as ex:
        assert str(ex)==why,(ex,why)
        return
    raise AssertionError(why)

d=json.loads(Path('candidate.json').read_text())
inputs(d)
for field,value,reason in [
    ('den',0,'denominator'),('c',[],'direction'),('c',[True],'direction'),
    ('c',[0,0],'direction'),('V',d['V']+[d['V'][0]],'indices'),
    ('V',[[0,0,1]],'indices'),('V',[[0,1,1]],'indices'),
    ('V',[[1,-1,1]],'indices'),('V',[[1,1,1.0]],'orbit'),
    ('V',[],'potential distance'),('den',d['den']*2,'potential distance')]:
    t=deepcopy(d)
    t[field]=value
    reject(lambda: inputs(t),reason)
reject(lambda: bound(d,9,128),'tail ratio')
reject(lambda: bound(d,14,128),'tail size')
# A changed direction need not permit a useful interval.
reject(lambda: bound(dict(d,c=[0,1]),6,256),'Temple test')
lo,hi,err,_=bound(dict(d,c=[1]),6,256)
assert lo<1 and 10*hi>11
print('14 invalid or inadequate trials rejected; Gaussian gives only a broad interval')

# Use pi < 22/7, sqrt(pi) < 1.78, sqrt(2) < 1.42.
B=F(22,7)
a=F('1.78')
assert a*a>B and F('1.42')**2>2
assert 1+2*a<5
assert 5-4*(1-F('.998')**2)>F('4.98')
assert F('4.98')-F('2.221')>F('2.7')
assert F('2.7')*4-4>3 and 3+4+F('2.221')*4<16
assert 5-4*(1-F('.997')**2)>F('4.9')
assert F('2.221')*F('1.8e-7')+2*F('1e-6')+2*B*F('2e-5')<F('.00015')
assert F('2.22115')<F('1.5')**2
assert 1+F('2.221')*3<10 and 2*a<4
assert 10+2*a*(10+F('1.42')*3)<4*20
x=F('.002')
b=F('4e-5')*(x+F('2e-5'))
assert (F('.51')*x-F('.00015')-b)>0
assert (F('.51')*x-F('.00015')-b)**2>9*b
assert F('.98')-F('2.221')/F('4.9')>F('.52')
assert F('.97')-F('2.238')/F('4.9')>F('.5')
assert F('.64')**2>F('.4')
assert F('.1')+F('.048')*F('.64')+F('2.7e-5')<F('.14')
assert F('.32')+F('.048')*F('.4')+F('5.4e-5')*F('.64')<F('.34')
assert F('.34')+2*F('.14')**2<F('.38')
print('rational bootstrap, gap, response and scale margins OK')

