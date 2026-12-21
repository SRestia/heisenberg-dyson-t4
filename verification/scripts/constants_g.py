from mpmath import mp, quad, besseli, exp, inf, zeta, pi
mp.dps=30
def g(z):
    return quad(lambda t: exp(-6*t)*besseli(z[0],2*t)*besseli(z[1],2*t)*besseli(z[2],2*t),[0,1,10,100,inf])
g0=g((0,0,0)); g1=g((1,0,0)); g11=g((1,1,0))
al=6*g0-1; Ga=6*(g1-g11)
print('g0',g0,'g1',g1,'g0-1/6',g0-mp.mpf(1)/6,'g11',g11)
print('alpha',al,'Gamma',Ga)
for S in [0.5,1,1.5,2]:
    S=mp.mpf(S); br=1+al/(3*S)+4*Ga/(3*(2*S-Ga))
    print(S,'bracket',br,'coef',3*zeta(1.5)*zeta(2.5)/(512*pi**3*S**5)*br)
