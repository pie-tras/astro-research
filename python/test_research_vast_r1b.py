"""Offline R1b-cat code and selection guard checks."""
import unittest
import tempfile
from pathlib import Path
from astropy.io import fits
from astropy.time import Time

import numpy as np

from research_vast_r1b_synthetic import gls,reference,conditioned,support,mcnemar_power,threshold,calibration,flag_report,loo_gls
from research_vast_r1b_preflight import intervals_state,propagate,offset,bjd,position_at,mast_search_radius,tess_association,canonical_tic,overlapping_products,tess_screen
from research_vast_r1b_screen import field_split,independent_visits


class TestR1b(unittest.TestCase):
    def test_gls_known_signed_amplitude(self):
        g=np.array([0.,1.,0.,1.,0.,1.,0.,1.])
        y=4.-.7*g
        C=np.diag(np.linspace(.1,.2,len(g)))+.03*np.ones((len(g),len(g)))
        a=gls(y,g,C)
        np.testing.assert_allclose(a,reference(y,g,C),atol=1e-10)
        self.assertAlmostEqual(a[0],-.7)
        self.assertGreater(conditioned(y,g,C)["score"],0)

    def test_gls_independent_reference_nuisance(self):
        rng=np.random.default_rng(77)
        g=np.array([0,1,0,1,0,1,0,1.])
        nuisance=np.arange(len(g))/len(g)
        C=.02**2*(.5**abs(np.subtract.outer(np.arange(len(g)),np.arange(len(g)))))+np.eye(len(g))*.1
        y=2+3*g+.6*nuisance+rng.multivariate_normal(np.zeros(len(g)),C)
        np.testing.assert_allclose(gls(y,g,C,nuisance),reference(y,g,C,nuisance),rtol=1e-10)
        self.assertIsNone(conditioned(y,g,C,g))
        self.assertIsNone(conditioned(y,np.ones(len(g)),C))

    def test_single_event_loo(self):
        g=np.array([1.,0.,0.,1.,0.,0.,1.,0.])
        y=np.ones(len(g));y[0]+=10
        self.assertTrue(support(g))
        # Removal of lone event makes robust score approximately zero.
        self.assertLess(conditioned(y,g,np.eye(len(y)))["score"],1e-8)

    def test_mast_high_pm_epoch_cone_and_match(self):
        c=dict(ra_deg=359.9995,dec_deg=60.,pmra_masyr=565.,pmdec_masyr=-125.,
               epochs=[dict(mjd_start=60600.,mjd_end=60600.01)])
        tmin=60590.;tmax=60615.
        pos=dict(provenance_name="SPOC",dataURL="mast:TESS/product/example_lc.fits",
                 target_name="00012345",t_min=tmin,t_max=tmax,t_exptime=120.,
                 obsid=1,sequence_number=88)
        j2000=position_at(c,2000.)
        self.assertGreater(offset(*j2000,c["ra_deg"],c["dec_deg"]),5.)
        self.assertLess(offset(*j2000,c["ra_deg"],c["dec_deg"])+4.999,
                        mast_search_radius(c)*3600)
        for label,year in [("J2000",2000.),("J2015.5",2015.5),("J2016",2016.),
                           ("observation_midpoint",Time((tmin+tmax)/2,format="mjd").jyear)]:
            ra,dec=position_at(c,year)
            m=tess_association(dict(pos,s_ra=ra,s_dec=dec),c)
            self.assertEqual(m["closest_epoch"],label)
            self.assertEqual(m["tic"],"12345")
            self.assertAlmostEqual(m["separation_arcsec"],0.,places=6)
        # Padding is retrieval-only: a position far from all plausible epochs
        # inside the expanded cone is still rejected.
        self.assertIsNone(tess_association(dict(pos,s_ra=c["ra_deg"],s_dec=c["dec_deg"]+8/3600),c))
        self.assertIsNone(tess_association(dict(pos,s_ra=j2000[0],s_dec=j2000[1],target_name="not a TIC"),c))

    def test_mast_unique_tic_and_header_guard(self):
        c=dict(ra_deg=10.,dec_deg=-20.,pmra_masyr=200.,pmdec_masyr=-300.,
               epochs=[dict(mjd_start=60600.,mjd_end=60600.01)])
        ra,dec=position_at(c,2000.)
        p=dict(provenance_name="SPOC",dataURL="mast:TESS/product/example_lc.fits",
               target_name="00012345",t_min=60590.,t_max=60615.,t_exptime=120.,
               s_ra=ra,s_dec=dec,obsid=1,sequence_number=88)
        products,err=overlapping_products(dict(status="COMPLETE",data=[p,dict(p,target_name="TIC 12345",obsid=2)]),c)
        self.assertIsNone(err);self.assertEqual(len(products),1)
        self.assertEqual(canonical_tic("TIC 00012345"),"12345")
        self.assertEqual(overlapping_products(dict(status="COMPLETE",data=[p,dict(p,target_name="999",obsid=2)]),c),
                         ([],"multiple TIC IDs"))
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"bad.fits"
            fits.HDUList([fits.PrimaryHDU(header=fits.Header({"TICID":999})),fits.BinTableHDU()]).writeto(path)
            with self.assertRaisesRegex(ValueError,"TIC ID mismatch"):tess_screen(path,p,c)

    def test_conditional_control_denominator(self):
        rows=[dict(score=float(i)) for i in range(150)]+[dict(score=None) for _ in range(100)]
        cal=calibration(rows,"score")
        self.assertEqual(cal["n_evaluated"],150)
        self.assertEqual(cal["target_flag_count"],7)
        r=flag_report(rows,"score",cal["threshold"])
        self.assertEqual(r["flagged"],7)
        self.assertAlmostEqual(r["rate_overall"],7/250)
        self.assertAlmostEqual(r["rate_evaluated"],7/150)
        self.assertIsNone(calibration([dict(score=None)],"score")["threshold"])

    def test_batched_loo_parity(self):
        rng=np.random.default_rng(88)
        n=11;g=np.array([0,1,0,1,0,1,0,1,0,0,0.])
        nuisance=np.linspace(0,1,n)
        x=rng.normal(size=(n,n));C=x@x.T+np.eye(n)*.1
        y=3+.9*g+.2*nuisance+rng.multivariate_normal(np.zeros(n),C)
        actual=loo_gls(y,g,C,nuisance)
        expected=[]
        for j in range(n):
            k=np.arange(n)!=j
            expected.append(gls(y[k],g[k],C[np.ix_(k,k)],nuisance[k]))
        np.testing.assert_allclose(actual,expected,rtol=1e-9,atol=1e-9)

    def test_exposure_dilution_unknown(self):
        t=np.arange(.05,1,.1)
        f=np.ones(len(t));f[:5]=1.1;e=np.full(len(t),.002);q=np.ones(len(t),bool)
        result=intervals_state(t,f,e,q,.1,0,1,1.,.005)
        self.assertAlmostEqual(result["good_coverage"],1)
        self.assertAlmostEqual(result["g"],.5)
        self.assertEqual(result["state"],"mixed")
        q[:5]=False
        result=intervals_state(t,f,e,q,.1,0,1,1.,.005)
        self.assertIsNone(result["g"])
        self.assertAlmostEqual(result["classified_coverage"],.5)
        # Overlapping cadence intervals must not double count.
        result=intervals_state(np.array([.3,.5]),np.array([1.1,1.]),np.array([.002,.002]),
            np.array([True,True]),.4,0,1,1.,.005)
        self.assertAlmostEqual(result["good_coverage"],.6)
        self.assertIsNone(result["g"])

    def test_time_and_propagation(self):
        ra,dec=propagate(359.9999,60.,2016.,100.,0.,2024.5)
        self.assertAlmostEqual(offset(ra,dec,359.9999,60.),.85,places=5)
        bd=bjd(np.array([60110.,60110.+1/1440]),10.,20.)
        self.assertAlmostEqual((bd[1]-bd[0])*86400,60.,delta=.02)
        self.assertLess(abs(bd[0]-(60110.+2400000.5)),.01)

    def test_grouping_and_independent_days(self):
        c=[dict(source=1,fields=["A"],r1a_seen=True),dict(source=2,fields=["B"],r1a_seen=False),
           dict(source=3,fields=["A","B"],r1a_seen=False),dict(source=4,fields=["C"],r1a_seen=False)]
        split=field_split(c)
        self.assertEqual(split[1],split[3]);self.assertEqual(split[2],split[3])
        self.assertEqual(split[2]["partition"],"development")
        self.assertNotEqual(split[4]["group"],split[3]["group"])
        self.assertEqual(field_split(c,["C"])[4]["partition"],"development")
        epochs=[dict(mjd_start=t,state="on") for t in [1.,1.1,2.2]]
        self.assertEqual(independent_visits(epochs,"on"),2)

    def test_threshold_and_exact_power(self):
        cut=threshold([None,1.,2.,3.,4.,5.],2)
        self.assertEqual(sum(x>cut for x in [1,2,3,4,5]),2)
        self.assertEqual(mcnemar_power(0,.3,.3),0)
        self.assertAlmostEqual(mcnemar_power(10,.3,.3),.0473489874,places=9)

if __name__=="__main__":
    unittest.main()

