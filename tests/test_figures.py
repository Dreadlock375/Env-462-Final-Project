"""Regression tests for the standalone read-only figure workflow."""
import datetime as dt
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from karakoram.common import atomic_json, sha, write_csv
from karakoram.figures import catchment, historical as h
from karakoram.figures import __main__ as cli


class FigureTests(unittest.TestCase):
    def test_contributing_area(self):
        cells={(0,0):(0,0,3),(0,1):(1,0,5),(1,1):(1,1,7)}
        a=catchment.contributing_area(cells,[((0,0),(1,1)),((0,1),(1,1))]); self.assertEqual(a[(1,1)],15)
        with self.assertRaisesRegex(RuntimeError,'cycle'):
            catchment.contributing_area(cells,[((0,0),(0,1)),((0,1),(0,0))])

    def test_boundary_edges_and_rendered_network(self):
        cells={(0,0):(73.,35.,700.),(0,1):(73.+1/12,35.,800.)}
        self.assertEqual(len(catchment.boundary_segments(cells,1/12)),6)
        with tempfile.TemporaryDirectory() as tmp, patch.object(catchment,'fine_routes',return_value=[((0,0),(0,1))]):
            class F:
                spacing=1/12; outlet=(73.+1/12,35.); fine=True
                def routing_source(self,name): return Path(tmp)/name
                def save(self,fig,name): h.save_image(fig,Path(tmp)/(name+'.png'))
            catchment.network(F(),cells); self.assertGreater((Path(tmp)/'drainage_network.png').stat().st_size,1000)

    def test_receipt_selection_and_link(self):
        with tempfile.TemporaryDirectory() as tmp:
            b=Path(tmp); a=b/'analysis/a'; a.mkdir(parents=True); d=b/'diagnostics/d'; d.mkdir(parents=True)
            atomic_json(a/'report.json',dict(status='ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL',production_report_sha256='p',historical_available=True)); atomic_json(d/'report.json',dict(status='ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL',production_report_sha256='p',analysis_report_sha256=sha(a/'report.json')))
            self.assertEqual(cli.receipts(b,'p'),(a,d))
            with self.assertRaises(RuntimeError): cli.receipts(b,'q')
            with self.assertRaises(RuntimeError): cli.receipts(b,'p',a,None)

    def test_table_manifest_does_not_require_old_png(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); f=p/'table.csv'; f.write_text('x\n1\n'); atomic_json(p/'report.json',dict(status='OK',outputs={'table.csv':sha(f),'figures/old.png':'unavailable'})); inputs={}
            t,_=cli.table_set(p,('table',),'OK',inputs,p); self.assertEqual(t['table'].x.tolist(),[1]); self.assertEqual(len(inputs),2)
            f.write_text('x\n2\n')
            with self.assertRaisesRegex(RuntimeError,'checksum differs'): cli.table_set(p,('table',),'OK',{},p)

    def test_output_manifest_immutable_and_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); src=p/'input.csv'; src.write_text('x\n1\n')
            def render(group,out,inputs,root,*args):
                cli.record(src,inputs,root); fig,ax=h.plt.subplots(figsize=(2,2)); ax.plot([1,2]); h.save_image(fig,out/'one.png'); return []
            with patch.object(cli,'render',side_effect=render):
                a=cli.generate('future',root=p); self.assertEqual(a,cli.generate('future',root=p)); self.assertEqual(src.read_text(),'x\n1\n'); (a/'one.png').write_text('broken')
                with self.assertRaisesRegex(RuntimeError,'checksum differs'): cli.generate('future',root=p)
                b=cli.generate('future',root=p,force=True); self.assertNotEqual(a,b); self.assertEqual((a/'one.png').read_text(),'broken')

    def test_historical_comparison_reconciles_and_refuses_tampering(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(h,'ROOT',Path(tmp)):
            root=Path(tmp); fixed=root/'results/5min/production'; fixed.mkdir(parents=True); basin=root/'results/5min/glaciers/transient/basin'; run=basin/'cwatm'; run.mkdir(parents=True)
            dates=[dt.date(2006,1,1)+dt.timedelta(days=i) for i in range(5113)]; o=2200+1500*np.sin(np.arange(len(dates))*2*np.pi/365.25); rows=[]; budget=[]; paired=[]
            for d,q in zip(dates,o):
                fixed_end=q*1.02; fixed_mean=q*1.01; transient_end=q*.99; transient_mean=q*.98
                rows.append(dict(date=str(d),observed_m3s=q,end_of_day_m3s=fixed_end,daily_mean_m3s=fixed_mean))
                budget.append(dict(date=str(d),outlet_end_m3s=transient_end,outlet_m3=transient_mean*86400))
                paired.append(dict(date=str(d),observed_m3s=q,fixed_end_of_day_m3s=fixed_end,fixed_daily_mean_m3s=fixed_mean,transient_end_of_day_m3s=transient_end,transient_daily_mean_m3s=transient_mean))
            write_csv(fixed/'daily_paired.csv',rows); atomic_json(fixed/'report.json',dict(outputs={'daily_paired.csv':sha(fixed/'daily_paired.csv')})); write_csv(run/'budget_daily.csv',budget); atomic_json(run/'report.json',dict(status='BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL',outputs={'budget_daily.csv':sha(run/'budget_daily.csv')})); write_csv(basin/'comparison_daily.csv',paired)
            f=h.Figures('.',('png',),'5min'); names=[]
            def save(fig,name): names.append(name); h.plt.close(fig)
            with patch.object(f,'save',side_effect=save): h.paired_hydrology(f)
            self.assertEqual(len(names),20); self.assertEqual(len(set(names)),20)
            paired[0]['transient_daily_mean_m3s']+=1; write_csv(basin/'comparison_daily.csv',paired)
            with self.assertRaisesRegex(RuntimeError,'reconcile'): h.paired_hydrology(h.Figures('.',('png',),'5min'))

if __name__=='__main__': unittest.main()
