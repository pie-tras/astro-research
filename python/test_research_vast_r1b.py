"""Offline R1b-cat code and selection guard checks."""
import unittest

import numpy as np

from research_vast_r1b_synthetic import gls,reference,conditioned,support,mcnemar_power,threshold
from research_vast_r1b_preflight import intervals_state,propagate,offset,bjd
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
