import sys, h5py, numpy as np
def show(name, obj):
    if isinstance(obj, h5py.Dataset):
        info = f"DS {name} {obj.shape} {obj.dtype}"
        print(info)
        if obj.size and obj.size <= 40:
            print("    ", obj[()])
        elif obj.size:
            print("    first:", obj[0] if obj.ndim else obj[()])
    else:
        print(f"GRP {name}")
    for k, v in obj.attrs.items():
        s = repr(v)
        print(f"    @{k} = {s[:300]}")
for p in sys.argv[1:]:
    print("=====", p)
    with h5py.File(p, "r") as f:
        if "Modifications" in f:
            g = f["Modifications"]
            for k,v in g.attrs.items(): print("  root@",k,repr(v)[:200])
            g.visititems(show)
        else:
            print("no /Modifications")
