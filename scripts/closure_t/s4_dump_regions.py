import h5py, sys
f=h5py.File(r'a local work folder','r')
g=f['Geometry/Infiltration']
print(g['Attributes'][:], g['Polygon Info'][:], g['Polygon Parts'][:])
info=g['Polygon Info'][:]; parts=g['Polygon Parts'][:]; pts=g['Polygon Points'][:]
cc=f['Geometry/2D Flow Areas/VE_VermilionRi/Cells Center Coordinate'][:]
cells=[int(c) for c in sys.argv[1:]] or [68803]
for fi,(ps,pc,qs,qc) in enumerate(info):
    out=open(rf'a local work folder','w')
    out.write(f'filter 0\nparts {qc}\n')
    for q in range(qs,qs+qc):
        s,c=parts[q]; out.write(f'{c}\n')
        for x,y in pts[ps+s:ps+s+c]: out.write(f'{float(x)!r} {float(y)!r}\n')
    out.write(f'points {len(cells)}\n')
    for c in cells: out.write(f'{float(cc[c][0])!r} {float(cc[c][1])!r}\n')
    out.close()
print(cc[68803])
