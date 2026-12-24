from mpmath import iv as I
I.dps=32
def hur(s,q):
    x=64+q
    def power(t): return I.exp(-s*I.log(t))
    y=sum(power(k+q) for k in range(64))
    t=s/x
    z=x/(s-1)+I.mpf('0.5')
    for k,(a,b) in enumerate([(1,12),(-1,720),(1,30240),(-1,1209600),(1,47900160),(-691,1307674368000)],1):
        z+=t*a/b
        t=t*(s+2*k-1)*(s+2*k)/(x*x)
    return y+power(x)*z
s=I.mpc('0.5','14.13472514')
h=I.mpf('0.000001')
print(hur(s,I.mpf(1)))
print((hur(s+h,I.mpf(1))-hur(s-h,I.mpf(1)))/(2*h))
print(I.exp(-s*I.log(4))*(hur(s,I.mpf('0.25'))-hur(s,I.mpf('0.75'))))
print(4*20**12/(6**12*11*64**11))
