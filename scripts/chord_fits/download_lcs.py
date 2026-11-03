"""download_lcs.py: TESS light-curve FITS (SPOC 2-min LC, TESS-SPOC LC, QLP LC) for one target into work/chord_fits/lc/<tag>/,
then a sha256 list of the files (work/chord_fits/lc/<tag>/SHA256SUMS). DV time series and 20-s products are excluded.
usage: python scripts/chord_fits/download_lcs.py <tag> <tic> [provenances comma list]
       tags and TICs: wasp167 104024556, toi2954 464328419, epic202092782 337079474"""
import sys, os, shutil
from astroquery.mast import Observations
tag, tic = sys.argv[1], sys.argv[2]
provs = sys.argv[3].split(',') if len(sys.argv) > 3 else ['SPOC', 'TESS-SPOC', 'QLP']
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'work', 'chord_fits', 'lc', tag)
os.makedirs(out, exist_ok=True)
obs = Observations.query_criteria(target_name=str(tic), obs_collection=['TESS', 'HLSP'], dataproduct_type='timeseries')
obs = obs[[str(p) in provs for p in obs['provenance_name']]]
prods = Observations.get_product_list(obs)
keep = []
for p in prods:
    fn = str(p['productFilename'])
    if not fn.endswith('.fits') or 'dvt' in fn or 'dvm' in fn: continue
    if fn.endswith('_lc.fits') and 'fast' not in fn: keep.append(p)          # SPOC 2-min and TESS-SPOC (tess-spoc ..._lc.fits)
    elif 'qlp' in fn and fn.endswith('_llc.fits'): keep.append(p)
print(tag, tic, 'products kept', len(keep), flush=True)
from astropy.table import vstack
if keep:
    t = vstack([prods[[i for i, p in enumerate(prods) if p in keep]]]) if False else prods[[any(p['productFilename'] == k['productFilename'] for k in keep) for p in prods]]
    man = Observations.download_products(t, download_dir=out, cache=True)
    for r in man:
        src = str(r['Local Path']); dst = os.path.join(out, os.path.basename(src))
        if os.path.exists(src) and src != dst: shutil.move(src, dst)
        print(r['Status'], os.path.basename(src))
shutil.rmtree(os.path.join(out, 'mastDownload'), ignore_errors=True)
import hashlib, glob
with open(os.path.join(out, 'SHA256SUMS'), 'w') as fh:
    for fn in sorted(glob.glob(os.path.join(out, '*.fits'))):
        fh.write(hashlib.sha256(open(fn, 'rb').read()).hexdigest() + '  ' + os.path.basename(fn) + '\n')
