# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True
from libc.math cimport floor, fabs
def evaluate(const double[::1] t,const double[::1] f,double p,double d,double e):
    cdef Py_ssize_t n=t.shape[0],count=0,i
    cdef double a=0,b=0,x
    if n!=f.shape[0] or not (p>d>0):raise ValueError()
    for i in range(n):
        x=(t[i]-e)/p
        if fabs(x-floor(x+0.5))<(d/p)*0.5:
            count+=1
            a+=f[i]
        else:
            b+=f[i]
    if count==0 or count==n:raise ValueError()
    return b/(n-count)-a/count,count,n-count
