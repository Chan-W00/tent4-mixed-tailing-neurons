import nd2, numpy as np, glob
from PIL import Image
D=r"DATA_ROOT/inputs/F/[2025.09.22]_mPN_Supernova_(WT_vs_dFLOX)_DIV7-18_L10E-3_488TENT4B_594RFP_647MAP2"
V=r"DATA_ROOT/panels/Figure 1/figure 1f/panel/"
D=D.rstrip("/")+"/"   # archive 2026-10-23: path rewrite dropped the trailing slash
pans={i:np.asarray(Image.open(V+f"figure_1f_0{i}.png").convert("L")).astype(float) for i in range(1,5)}
for g,c in [("WT",1),("dFLOX",3)]:
    import os; f=D+[x for x in os.listdir(D) if f"_{g}_" in x and x.endswith(f"_20X_Cell_{c}.nd2")][0]
    with nd2.ND2File(f) as h:
        a=h.asarray(); print(g,c,h.sizes, h.voxel_size(), [ch.channel.name for ch in h.metadata.channels])
        try: print("  objective", h.metadata.channels[0].microscope.objectiveName, "zoom", h.metadata.channels[0].microscope.zoomMagnification)
        except Exception as e: print(e)
    axes=list(h.sizes.keys())
    ci=axes.index('C'); 
    mip=a.max(axis=axes.index('Z')) if 'Z' in axes else a
    ci2=[k for k in axes if k!='Z'].index('C')
    mip=np.moveaxis(mip,ci2,0)
    for ch in range(mip.shape[0]):
        m=mip[ch].astype(float)
        for i,p in pans.items():
            for k in range(4):
                r=np.corrcoef(np.rot90(m,k).ravel(),p.ravel())[0,1]
                rf=np.corrcoef(np.fliplr(np.rot90(m,k)).ravel(),p.ravel())[0,1]
                if max(r,rf)>0.6: print(f"  ch{ch} vs 1f_0{i} rot{k*90} r={r:.3f} flip r={rf:.3f}")
