import io
import unittest
from zipfile import ZipFile
from karakoram import release030 as r


class ReleaseAuditTests(unittest.TestCase):
    def test_dates_require_exact_sequence(self):
        rows=[{'date':'2020-02-28'},{'date':'2020-02-29'},{'date':'2020-03-01'}]
        r.dates(rows,'2020-02-28','2020-03-01')
        with self.assertRaises(RuntimeError): r.dates(rows[:2],'2020-02-28','2020-03-01')

    def test_exact_regression(self):
        r.regression([{'variable':'x','max_abs':'0','passed':'True'}],1)
        with self.assertRaises(RuntimeError): r.regression([{'variable':'x','max_abs':'0.001','passed':'True'}],1)

    def test_receipts(self):
        buf=io.BytesIO()
        with ZipFile(buf,'w') as z: z.writestr('a',b'valid')
        with ZipFile(buf) as z:
            a=r.Review(z); a.outputs('',{'a':r.digest(b'valid'),'not-in-archive':'irrelevant'})
            self.assertEqual(a.verified,{'a'}); self.assertEqual(a.absent,{'not-in-archive'})
            with self.assertRaises(RuntimeError): a.check('a',r.digest(b'bad'))

    def test_budget_does_not_double_count_snow_evap(self):
        row=dict(date='2020-01-01',precipitation=100,glacier_melt=20,glacier_rain=5,outlet_m3=90,land_et=20,channel_et=5,snow_evap=3,catchment_residual=0)
        for k in ('land','groundwater','concentration','channel'):
            row[k+'_storage_start_m3']=0; row[k+'_storage_end_m3']=10 if k=='land' else 0
        report=dict(catchment_residual_pct_input=0,daily_abs_residual_pct_input=0)
        self.assertEqual(r.budget([row],report,'2020-01-01','2020-01-01')['residual_m3'],0)
        row['outlet_m3']=91
        with self.assertRaises(RuntimeError): r.budget([row],report,'2020-01-01','2020-01-01')

    def test_transitions(self):
        row=dict(date='2020-01-01',index='1',old_glacier_fraction='.4',new_glacier_fraction='.5',residual_m3='0.0001')
        self.assertEqual(r.transitions([row],2020,2020,1),.0001)
        with self.assertRaises(RuntimeError): r.transitions([row,row],2020,2020,2)
        with self.assertRaises(RuntimeError): r.transitions([dict(row,new_glacier_fraction=1.1)],2020,2020,1)
