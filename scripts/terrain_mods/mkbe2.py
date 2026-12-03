import json, h5py, numpy as np
cells=json.load(open('base/be09_cells.json'))
o=h5py.File('base/be09.oracle.hdf','r')
g=o['Geometry/2D Flow Areas']
a=[k for k in g if isinstance(g[k],h5py.Group) and 'Cells Minimum Elevation' in g[k]][0]
zmin=g[a]['Cells Minimum Elevation'][()]
mods=[]
def pent(cx,cy,r):
    ang=np.deg2rad([13,85,161,229,300]); rr=r*np.array([0.9,0.7,0.85,0.75,0.95])
    return [[float(cx+q*np.cos(t)),float(cy+q*np.sin(t))] for q,t in zip(rr,ang)]
for k,(c,r,(x,y)) in enumerate(cells):
    r=0.55*r; z=float(zmin[c])
    if k==0: mods.append({"kind":"polygon","name":f"P{c}","elevation":round(z+2.37,3),"mode":"set_value","polygon_coords":pent(x,y,r)})
    if k==1: mods.append({"kind":"ellipse","name":f"E{c}","mode":"take_lower","ellipses":[{"center":[x+1.3,y-2.1],"radius_x":r*0.9,"radius_y":r*0.6,"elevation":round(z-1.71,3)}]})
    if k==2: mods.append({"kind":"channel","name":f"C{c}","polyline_points":[[x-0.8*r,y-0.2*r],[x+0.8*r,y+0.25*r]],"width":4.0,"left_slope":2.0,"right_slope":1.5,"max_extent":0.5*r,"profile_points":[[0,round(z-0.4,3)],[r,round(z-1.1,3)]],"mode":"take_lower"})
    if k==3: mods.append({"kind":"high_ground","name":f"L{c}","polyline_points":[[x-0.7*r,y+0.3*r],[x+0.75*r,y-0.2*r]],"top_width":6.0,"left_slope":3.0,"right_slope":2.0,"max_extent":0.5*r,"profile_points":[[0,round(z+3.2,3)],[0.6*r,round(z+3.9,3)],[1.2*r,round(z+3.5,3)]],"mode":"take_higher"})
    if k==4: mods.append({"kind":"polygon","name":f"H{c}","elevation":round(z+1.13,3),"mode":"take_higher","polygon_coords":pent(x,y,r)})
    if k==5: mods.append({"kind":"polygon","name":f"T{c}","elevation":round(z+0.61,3),"mode":"set_value","polygon_coords":pent(x,y,r)})
    if k==6: mods.append({"kind":"ellipse","name":f"F{c}","mode":"set_value","ellipses":[{"center":[x,y],"radius_x":r*0.5,"radius_y":r*0.8,"elevation":round(z+0.9,3)}]})
json.dump({"base":"be09","geom":"BaldEagleDamBrk.g09","terrain":"Terrain/Terrain50.hdf","mods":mods},open('specs/be_multi.json','w'),indent=1)
print(len(mods))
