"""Phase-screen atmospheric PSF simulation with psf-weather-station (psfws).

Generates the data for nb/09_psfws_atm_simulation.ipynb. For each simulated
"visit":

1. Build a 6-layer GalSim phase-screen atmosphere with
   ``psfws.simulate_atm_psf.AtmosphericPSF`` (the imSim-style wrapper shipped
   with psfws). Wind speed/direction and the relative turbulence weight of each
   layer come from psfws (ECMWF ERA5 reanalysis for Cerro Pachon + ground-layer
   telemetry), the outer scale L0 is drawn from a truncated log-normal around
   25 m, and r0 is calibrated so that the von Karman FWHM matches a target
   zenith 500-nm seeing scaled to the band and airmass. Atmosphere ONLY: no
   optics, no instrument blur, no detector effects beyond pixel convolution.
2. Photon-shoot ``N_STAR`` stars at random positions on one LSSTCam detector
   (13.65' square at the boresight) for each requested exposure time, using the
   same screens (t0 = 0) so the exposure-time dependence is measured on a
   fixed atmosphere.
3. Reproduce the real-data stamp pipeline (../scripts/extract_star_stamps.py
   and ../scripts/shapelet_psf.py): each star gets a random sub-pixel position;
   a 51x51 stamp is cut at the ROUNDED measured centroid; stamps are
   flux-normalised and mean-stacked; the stack is fitted with a bmax = 6
   galsim.Shapelet with sigma from HSM, normalization 'sb', about the stamp
   centre. Single-star stamps are fitted too. Every stamp is ALSO fitted about
   its HSM centroid (``*_bvec_c``), which removes the sub-pixel registration
   term and isolates the intrinsic asymmetry of the profile.
4. A shot-noise control: a point-symmetric von Karman profile with the same r0
   and L0, photon-shot with the same photon count and run through the same
   pipeline. Its odd-m power is pure photon noise + registration, so the
   atmosphere's own contribution is (atm - control).

Usage (bare python, no LSST stack needed; psfws installed from source):

    python sim_psfws_atm.py --n-atm 100 --workers 4

One .npz per atmosphere is written to ../../data/psfws_atm_sim/ so the run is
resumable.
"""

import argparse
import multiprocessing as mp
import os
import time
import warnings
from pathlib import Path

import numpy as np

STAMP = 51
BIG = 71                    # drawing box, before cutting the 51x51 stamp
PIXEL_SCALE = 0.2
BMAX = 6
DET_HALF = 4096 * PIXEL_SCALE / 2      # half-width of one LSSTCam CCD, arcsec

OUT_DIR = Path(__file__).resolve().parent.parent.parent / 'data' / 'psfws_atm_sim'


def fit_stamp(arr):
    """ShapeletFitter._fit_stamp from ../scripts/shapelet_psf.py (fit about the
    stamp centre, as the real pipeline does), plus a second fit about the HSM
    centroid that removes the sub-pixel registration term.

    Returns (bvec_pipeline, bvec_centred, sigma [arcsec], g1, g2)."""
    import galsim
    img = galsim.Image(arr.astype(np.float64), scale=PIXEL_SCALE)
    hsm = galsim.hsm.FindAdaptiveMom(img)
    sigma = hsm.moments_sigma * PIXEL_SCALE
    shp = galsim.Shapelet.fit(sigma, BMAX, img, normalization='sb')
    shp_c = galsim.Shapelet.fit(sigma, BMAX, img, center=hsm.moments_centroid,
                                normalization='sb')
    return (shp.bvec.copy(), shp_c.bvec.copy(), sigma,
            hsm.observed_shape.g1, hsm.observed_shape.g2)


def cut_stamp(big):
    """Cut a 51x51 stamp at the rounded HSM centroid, as the real pipeline does
    with the rounded catalogue centroid; return it flux-normalised."""
    import galsim
    mom = galsim.hsm.FindAdaptiveMom(big)
    ix = int(round(mom.moments_centroid.x)) - big.xmin   # 0-indexed array col
    iy = int(round(mom.moments_centroid.y)) - big.ymin
    h = STAMP // 2
    s = big.array[iy - h: iy + h + 1, ix - h: ix + h + 1].astype(np.float64)
    assert s.shape == (STAMP, STAMP), s.shape
    return s / s.sum()


def run_one(k, args):
    warnings.filterwarnings('ignore')
    import galsim
    from psfws.simulate_atm_psf import AtmosphericPSF

    out = OUT_DIR / f'{args.tag}_{k:04d}.npz'
    if out.exists():
        return k, 'exists'
    t_start = time.time()

    rng = np.random.default_rng(args.seed * 100_003 + k)
    # Zenith 500-nm seeing: log-normal, median 0.7", clipped to [0.4, 1.4]".
    raw_seeing = float(np.clip(np.exp(rng.normal(np.log(0.7), 0.25)), 0.4, 1.4))
    alt_deg = float(rng.uniform(45.0, 89.0))
    az_deg = float(rng.uniform(0.0, 360.0))
    airmass = 1.0 / np.sin(np.radians(alt_deg))

    grng = galsim.BaseDeviate(int(args.seed * 1_000_003 + k))
    bs = galsim.CelestialCoord(0 * galsim.degrees, 0 * galsim.degrees)
    apsf = AtmosphericPSF(alt=alt_deg * galsim.degrees, az=az_deg * galsim.degrees,
                          band=args.band, rng=grng, boresight=bs,
                          rawSeeing=raw_seeing, airmass=airmass,
                          exptime=max(args.exptimes), nlayers=args.nlayers,
                          screen_size=args.screen_size)
    atm, aper, lam = apsf.atm, apsf.aper, apsf.wlen_eff
    t_build = time.time() - t_start

    layers = dict(
        altitude=np.array([s.altitude for s in atm]),       # km above telescope
        r0_500=np.array([s.r0_500 for s in atm]),           # per-layer r0
        L0=np.array([s.L0 for s in atm]),
        vx=np.array([s.vx for s in atm]),
        vy=np.array([s.vy for s in atm]),
    )
    r0_500_eff = float(atm.r0_500_effective)
    L0 = float(layers['L0'][0])

    # Star positions on one CCD centred on the boresight, sub-pixel offsets, and
    # photon-shooting seeds. The same positions and offsets are reused for every
    # exposure time and for the control.
    thx = rng.uniform(-DET_HALF, DET_HALF, args.n_star)
    thy = rng.uniform(-DET_HALF, DET_HALF, args.n_star)
    sub = rng.uniform(-0.5, 0.5, (args.n_star, 2))
    pseeds = rng.integers(1, 2**31 - 1, (len(args.exptimes) + 1, args.n_star))

    def draw(prof, j, seed):
        big = galsim.Image(BIG, BIG, scale=PIXEL_SCALE)
        prof.drawImage(image=big, method='phot', n_photons=int(args.nphot),
                       offset=galsim.PositionD(*sub[j]), rng=galsim.BaseDeviate(int(seed)))
        return cut_stamp(big)

    res = dict(k=k, band=args.band, lam=lam, raw_seeing=raw_seeing, alt=alt_deg,
               az=az_deg, airmass=airmass, r0_500_eff=r0_500_eff, L0=L0,
               target_fwhm=apsf.targetFWHM, nphot=args.nphot, n_star=args.n_star,
               exptimes=np.array(args.exptimes, dtype=float), thx=thx, thy=thy,
               screen_size=args.screen_size, t_build=t_build,
               **{f'layer_{key}': v for key, v in layers.items()})

    def process(stamps, label):
        stamps = np.array(stamps)
        stack = stamps.mean(axis=0)
        b, bc, sig, g1, g2 = fit_stamp(stack)
        single = [fit_stamp(s) for s in stamps]
        res[f'{label}_stack'] = stack.astype(np.float32)
        res[f'{label}_stack_bvec'] = b
        res[f'{label}_stack_bvec_c'] = bc
        res[f'{label}_stack_sigma'] = sig
        res[f'{label}_stack_g'] = np.array([g1, g2])
        res[f'{label}_single_bvec'] = np.array([x[0] for x in single])
        res[f'{label}_single_bvec_c'] = np.array([x[1] for x in single])
        res[f'{label}_single_sigma'] = np.array([x[2] for x in single])
        res[f'{label}_single_g'] = np.array([[x[3], x[4]] for x in single])

    for e, texp in enumerate(args.exptimes):
        stamps = []
        for j in range(args.n_star):
            psf = atm.makePSF(lam, aper=aper, theta=(thx[j] * galsim.arcsec,
                                                     thy[j] * galsim.arcsec),
                              t0=0.0, exptime=float(texp))
            stamps.append(draw(psf, j, pseeds[e, j]))
        process(stamps, f'atm{int(round(texp))}s')

    # Point-symmetric control: long-exposure von Karman with the same r0, L0.
    r0_lam = r0_500_eff * (lam / 500.0) ** 1.2
    ctrl = galsim.VonKarman(lam=lam, r0=r0_lam, L0=L0)
    stamps = [draw(ctrl, j, pseeds[-1, j]) for j in range(args.n_star)]
    process(stamps, 'ctrl')

    res['t_total'] = time.time() - t_start
    np.savez_compressed(out, **res)
    # Release the shared screen arrays GalSim keeps in a module-level cache.
    galsim.phase_screens._GSScreenShare.clear()
    return k, f'build {t_build:.0f}s total {res["t_total"]:.0f}s'


def _star(a):
    return run_one(*a)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--n-atm', type=int, default=100)
    p.add_argument('--n-star', type=int, default=50)
    p.add_argument('--nphot', type=float, default=1e6)
    p.add_argument('--band', default='i')
    p.add_argument('--exptimes', default='1,5,15,30')
    p.add_argument('--nlayers', type=int, default=6)
    p.add_argument('--screen-size', type=float, default=409.6)
    p.add_argument('--seed', type=int, default=2026)
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--tag', default=None)
    args = p.parse_args()
    args.exptimes = [float(x) for x in args.exptimes.split(',')]
    if args.tag is None:
        args.tag = f'psfws_{args.band}'
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    tasks = [(k, args) for k in range(args.n_atm)]
    ctx = mp.get_context('spawn')
    with ctx.Pool(args.workers, maxtasksperchild=1) as pool:
        for k, msg in pool.imap_unordered(_star, tasks):
            print(f'[{time.strftime("%H:%M:%S")}] atm {k:4d}: {msg}', flush=True)


if __name__ == '__main__':
    main()
