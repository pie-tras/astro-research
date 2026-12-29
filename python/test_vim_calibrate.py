import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from vim_calibrate import NS_YEAR, TREF, prepare, evaluate, run


def fixture(mode='offset', seed=913):
    rng = np.random.default_rng(seed)
    ast, phot, flags, events = [], [], [], []
    for k in range(80):
        tid = 10**17+k
        ang, t, pf = rng.uniform(0, 2*np.pi), rng.uniform(-2.5,2.5), rng.uniform(-1,1)
        ck = rng.uniform(-6,5,10)
        event = k < (1 if mode == 'single' else 20)
        g = 1000/(900 if event else 1000)-1
        e,n = np.sin(ang),np.cos(ang)
        D = np.array([30.,-20.]) if mode == 'offset' else np.zeros(2)
        y = (e*5 + n*2 + pf*12 + t*(e*3+n*4) + g*(D@[e,n])
             - ck*(.04+.3*event) + 2*np.cos(3*ang) + 1.5*np.sin(3*ang)
             + rng.normal(0,.35))
        y[0] = 1e9  # SM must never be used
        a = dict(source_id=123, transit_id=tid, ra0=50., dec0=20.,
                 centroid_pos_al=y.tolist(), centroid_pos_error_al=[.35]*10,
                 scan_pos_angle=[float(np.rad2deg(ang))]*10, obs_time_tcb=[int(TREF+t*NS_YEAR)]*10,
                 obs_time_bary_corr=0., colour_factor_al=ck.tolist(), parallax_factor_al=pf,
                 agis_source_excess_noise=3., used_by_agis_al=[0]*10)
        ast.append(a)
        phot.append(dict(source_id=123,transit_id=tid,g_flux=900 if event else 1000,g_flux_error=2.,g_n_obs=9))
        flags.append(dict(source_id=123,transit_id=tid,al_used=k!=79,g_used=True,al_ccd_used=[True]*10))
        if event: events.append(tid)
    return ast,phot,flags,events


class TestVIM(unittest.TestCase):
    def check(self, mode):
        a,p,f,e=fixture(mode)
        return evaluate(*prepare(a,p,123,1000,f,e))

    def test_offset_and_flags(self):
        r=self.check('offset')
        self.assertEqual(r['n_visits'],79)
        self.assertEqual(r['skipped']['nss_not_used'],1)
        m=r['models']['joint_vim']
        np.testing.assert_allclose(m['D_mas'], [30,-20], atol=4)
        self.assertLess(m['nominal_p'], .001)
        self.assertTrue(np.linalg.eigvalsh(m['D_cov_mas2']).min()>0)

    def test_chromatic_null(self):
        r=self.check('null')['models']
        self.assertGreater(r['joint_vim']['nominal_p'], .001)

    def test_single(self):
        self.assertIn('fewer than three',self.check('single')['abstain'])

    def test_duplicate(self):
        a,p,f,e=fixture()
        with self.assertRaisesRegex(ValueError,'duplicate'):
            prepare(a+a[:1],p,123,1000,f,e)

    def test_manifest(self):
        a,p,f,e=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            for name,v in [('a',a),('p',p),('f',f)]:
                (d/(name+'.json')).write_text(json.dumps(v))
            m=[dict(source_id='123',role='published_vimf',verification='synthetic',reference={'D_mas':[30,-20]},ref_flux_g=1000,astrometry='a.json',photometry='p.json',flags='f.json',event_transit_ids=[str(i) for i in e])]
            (d/'manifest.json').write_text(json.dumps(m))
            run(d/'manifest.json',d/'out.json')
            r=json.loads((d/'out.json').read_text())['results'][0]
            self.assertNotIn('error',r)
            self.assertEqual(r['source_id'],'123')
            self.assertIn('difference_from_nss_mas',r['models']['joint_vim'])

if __name__=='__main__': unittest.main()
