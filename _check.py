"""Headless check of the viewer's data path: open both wells, read one field's image
and labels, no display needed. Runs wherever sync_viewer.py runs (Cheaha dev
container, the GCP image, a local env):

    DATASET=big1 python3 _check.py            # or any BRIEFLOW_OUTPUT / PLATE / WELL env
"""
import os, sys, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sync_viewer import _open_well, _field_paths, _squeeze2d, SBS_ZARR, PHE_ZARR, WELL
sbs = _open_well(SBS_ZARR, WELL); phe = _open_well(PHE_ZARR, WELL)
f = _field_paths(phe)[0]
for well, tag in ((sbs, 'SBS'), (phe, 'PHE')):
    c = well.get_image(f); a = c.get_image().get_array()[0]
    print(tag, 'image', a.shape)
    for ln in c.list_labels():
        la = _squeeze2d(c.get_label(name=ln).get_array())
        print('  label', ln, la.shape, 'dtype', la.dtype)
print('CHECK OK')
