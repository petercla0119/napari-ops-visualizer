import sys, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0,'/data/user/cspeters/napari-dev/code')
from sync_viewer import _open_well, _field_paths, SBS_ZARR, PHE_ZARR, WELL
sbs=_open_well(SBS_ZARR,WELL); phe=_open_well(PHE_ZARR,WELL)
f=_field_paths(sbs)[0]
for well,tag in ((sbs,'SBS'),(phe,'PHE')):
    c=well.get_image(f); a=c.get_image().get_array()[0,:,0,:,:]
    print(tag,'image',a.shape)
    for ln in c.list_labels():
        la=c.get_label(name=ln).get_array().squeeze()
        while la.ndim>2: la=la[0]
        print('  label',ln,la.shape,'dtype',la.dtype)
print('CHECK OK')
