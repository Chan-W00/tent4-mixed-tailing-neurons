import numpy as np, tifffile
import os as _os
# archive path 2026-10-23: both inputs (the two .ome.tif fields and the candidate crops)
# are in ../data, so this reads only from inside the archive
_D=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),"..","data")+"/"
S=_D
C=_D
for g,name,x,y in [("WT","wt4_r2_fov3_s1",44,186),("dCKO","dcko3_l1_fov3_s2",170,34)]:
    ins=tifffile.imread(C+f"candidate_07_{g}_{name}_inset_clean.tif").astype(float)
    a=tifffile.imread(S+f"{name}.ome.tif").astype(float)
    mip=a.max(0)  # (2,310,310)
    best=[]
    for ch in range(2):
      for k in range(3):
        if ins[...,k].std()==0: continue
        res=[]
        for dy in range(-3,4):
          for dx in range(-3,4):
            c=mip[ch,y+dy:y+dy+88,x+dx:x+dx+88]
            res.append((np.corrcoef(c.ravel(),ins[...,k].ravel())[0,1],dx,dy))
        r=max(res); best.append((ch,k)+r)
    for b in best: print(name,"ch%d vs rgb%d r=%.3f dx=%d dy=%d"%b)
    p=tifffile.TiffFile(C+f"candidate_07_{g}_{name}_inset_boxes.tif"); t=p.pages[0].tags
    print("  res tags", t.get('XResolution').value if t.get('XResolution') else None, (p.imagej_metadata or {}).get('unit'))
