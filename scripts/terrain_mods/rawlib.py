import numpy as np, h5py, json
G='Geometry/2D Flow Areas/2D Interior Area/'
def raw(base='muncie-raw', area='2D Interior Area'):
    info=np.fromfile(f'base/{base}/{area}.info.i32',dtype='<i4').reshape(-1,2)
    vals=np.fromfile(f'base/{base}/{area}.values.f32',dtype='<f4').reshape(-1,2)
    return [vals[s:s+n] for s,n in info]
def oracle(case):
    return h5py.File(f'cases/{case}/src/Muncie.g02.oracle.hdf','r')
def profile(f,i):
    s,n=f[G+'Faces Profile Info'][i]; return f[G+'Faces Profile Values'][s:s+n]
