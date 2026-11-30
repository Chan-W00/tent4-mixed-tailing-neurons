import nd2, numpy as np, cv2, os
from PIL import Image
D=r"DATA_ROOT/inputs/F/[2025.08.18]_mPN_AAV_Supernova_DIV7-18_WT_vs_FL_DS"
R=r"DATA_ROOT/inputs/Desktop/Spine_representative_images"
D=D.rstrip("/")+"/"; R=R.rstrip("/")+"/"   # archive 2026-10-23: path rewrite dropped the trailing slash
jobs=[("WT/[2025.08.18]_SN_DS_WT_ROI_7.nd2",["MAX_[2025.08.18]_SN_DS_WT_ROI_7-2.tif","MAX_[2025.08.18]_SN_DS_WT_ROI_7-1.tif"]),
      ("dCKO/[2025.08.22]_SN_DS_dCKO_ROI_9.nd2",["MAX_[2025.08.22]_SN_DS_dCKO_ROI_9-5.tif","MAX_[2025.08.22]_SN_DS_dCKO_ROI_9-3.tif"])]
for nf,tifs in jobs:
    with nd2.ND2File(D+nf) as h:
        a=h.asarray(); sz=h.sizes; vs=h.voxel_size()
        m=h.metadata.channels[0].microscope
        print(nf, sz, vs, [c.channel.name for c in h.metadata.channels], m.objectiveName, m.objectiveNumericalAperture, m.zoomMagnification)
    ax=list(sz.keys()); mip=a.max(axis=ax.index('Z')) if 'Z' in ax else a
    if mip.ndim==3:
        rest=[k for k in ax if k!='Z']; mip=mip.max(axis=rest.index('C'))
    mip=mip.astype(np.float32)
    for t in tifs:
        T=np.asarray(Image.open(R+t).convert("L")).astype(np.float32)
        best=(-1,)
        for ang in np.arange(0,360,1.0):
            h0,w0=mip.shape; M=cv2.getRotationMatrix2D((w0/2,h0/2),ang,1.0)
            rot=cv2.warpAffine(mip,M,(w0,h0))
            if T.shape[0]>rot.shape[0] or T.shape[1]>rot.shape[1]: continue
            res=cv2.matchTemplate(rot,T,cv2.TM_CCOEFF_NORMED); _,mx,_,loc=cv2.minMaxLoc(res)
            if mx>best[0]: best=(mx,ang,loc)
        print("  ",t,T.shape,"best r=%.3f angle=%g topleft=%s"%best)
