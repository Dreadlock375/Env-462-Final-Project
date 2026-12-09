import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from karakoram.ensemble_diagnostics import geometry_pair, extreme_tables, equivalent_flags

class EnsembleDiagnosticsTest(unittest.TestCase):
    def test_overlap_weighting_and_inventory_rule(self):
        m=pd.DataFrame({'overlap_fraction':[.5,.25,1.], 'overlap_km2':[2.,.1,1.]},index=['a','b','c'])
        area=np.array([[4e6,2e6],[.6e6,0.],[1e6,1e6]])
        volume=area*10
        w,v=geometry_pair(np.array(['a','b','c']),np.array(['dynamic','inventory','domain']),area,volume,m)
        np.testing.assert_allclose(w,[[2e6,1e6],[1e5,0],[1e6,1e6]])
        np.testing.assert_allclose(v,volume*np.array([.5,.25,1])[:,None])
    def test_invalid_id_and_area(self):
        m=pd.DataFrame({'overlap_fraction':[.5], 'overlap_km2':[1.]},index=['a'])
        with self.assertRaises(RuntimeError): geometry_pair(np.array(['b']),np.array(['dynamic']),np.ones((1,2)),np.ones((1,2)),m)
        with self.assertRaises(RuntimeError): geometry_pair(np.array(['a']),np.array(['dynamic']),-np.ones((1,2)),np.ones((1,2)),m)
    def test_flags_equivalent_across_float_formatting(self):
        a=pd.DataFrame([dict(model='a',scenario='ssp126',year=2040,metric='basin_area_m2',block_boundary=False,change_pct=5.1)])
        b=a.copy(); b.loc[0,'change_pct']+=1e-14
        self.assertTrue(equivalent_flags(a,b))
        b.loc[0,'change_pct']+=.01; self.assertFalse(equivalent_flags(a,b))
        b=a.copy(); b.loc[0,'year']=2041; self.assertFalse(equivalent_flags(a,b))
    def test_zero_events_undefined_severity(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); key=dict(model='a',scenario='ssp126',window='early')
            pd.DataFrame([dict(**key,peak_date=f'{y}-07-01') for y in range(2021,2041)]).to_csv(p/'empirical_annual_maxima.csv',index=False)
            pd.DataFrame([dict(**key,threshold_id='x',threshold_m3s=10,peak_m3s=15,span_days=3)]).to_csv(p/'high_flow_events.csv',index=False)
            pd.DataFrame([dict(**key,threshold_id='x',threshold_m3s=10,events=1),dict(**key,threshold_id='y',threshold_m3s=20,events=0)]).to_csv(p/'event_frequency_member.csv',index=False)
            v=extreme_tables(p)['event_severity']; self.assertEqual(len(v),2); self.assertTrue(np.isnan(v.loc[v.events==0,'median_peak_m3s'].iloc[0]))

if __name__=='__main__': unittest.main()
