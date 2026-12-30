"""Re-checks: (1) half-space solution, slab symbol, sign of slab kernel used in proof.md; (2) explicit Glen-Stokes surface pairs with negative
regularized pairing at eps=0.01, eta0=500 m, two meshes; (3) quartic/quadratic scaling in amplitude; (4) positive control: long ripple is positive."""
import sys; from slab import checks; from wedge import check; from pairs import run
bad=[]
def ok(c,m): print('PASS' if c else 'FAIL',m,flush=True); c or bad.append(m)
a,b,k1,k2=checks(); ok(a<1e-12,'half-space function G'); ok(b<1e-6,'slab symbol vs independent ODE solve'); ok(k1[1]<-.01 and k2[1]<-.003,f'slab kernel negative off the load: 1D {k1[1]:.4f}, 2D {k2[1]:.4f}')
e,n,r0=check(); ok(e<1e-8 and abs(n)<1e-6 and r0>1.4,f'ice-margin wedge exponents: smallest {r0:.3f} at angle pi/8')
r4=run('steep',40.,[1e-3,1.6e-2],4); r6=run('steep',40.,[1e-3],6); c=run('steep',90.,[1e-3],4)
ok(all(q['reg']<0 for q in r4+r6),'regularized pairing negative for explicit pairs (1 mm and 16 mm ripple)')
ok(abs(r4[0]['stokes']/r6[0]['stokes']-1)<.05,'mesh agreement within 5%')
ok(abs(r4[1]['stokes']/r4[0]['stokes']-1)<1e-3,'Stokes pairing quadratic in amplitude')
ok(abs(r4[1]['reg_over_stokes']/r4[0]['reg_over_stokes']/256-1)<.01,'regularization share grows like amplitude^2')
ok(c[0]['reg']>0,'control: 90 m ripple gives a positive pairing')
sys.exit(bool(bad))
