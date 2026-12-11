import unittest
from karakoram import ensemble_acquisition as e, future_preparation as p

class EnsembleAcquisitionTests(unittest.TestCase):
    def test_full_plan(self):
        plan=list(e.batches(e.MODELS,e.SCENARIOS))
        self.assertEqual(len(plan),145)
        self.assertEqual(len({b['relative_folder'] for b in plan}),145)
        self.assertEqual(len({path for b in plan for path in b['request']['paths']}),1305)
        self.assertEqual(sum(b['experiment']=='historical' for b in plan),10)
        for m in e.MODELS:
            for s in e.SCENARIOS:
                years=[y for b in plan if b['model']==m and b['experiment']==s for y in range(b['start'],b['end']+1)]
                self.assertEqual(years,list(range(2015,2101)))
    def test_pilot_reuse(self):
        old=p.request_plan()['requests']
        plan=list(e.batches(['GFDL-ESM4'],['ssp370']))
        self.assertEqual(len(plan),11)
        for b in plan:
            if b['key'] in old:
                self.assertEqual(b['request'],old[b['key']])
                self.assertEqual(e.BASE/b['relative_folder'],p.RAW/b['key'])
    def test_members_and_names(self):
        b=next(e.batches(['UKESM1-0-LL'],['ssp585']))
        self.assertIn('ukesm1-0-ll_r1i1p1f2_w5e5_historical_pr',b['request']['paths'][0])
        self.assertTrue(e.expected_names(b)['pr'].endswith('daily_2001_2010.nc'))
        self.assertEqual(len(e.expected_names(b)),9)
    def test_url_guard(self):
        with self.assertRaises(RuntimeError): e.check_url('https://example.org/file')
        self.assertEqual(e.check_url(p.API+'/test'),p.API+'/test')
    def test_payload(self):
        b=next(e.batches(['GFDL-ESM4'],['ssp370']))
        self.assertEqual(e.estimate(b),3652*20*27*9*4)

class ConcurrentAcquisitionTests(unittest.TestCase):
    def test_slow_batch_does_not_block_other_slots(self):
        import threading
        stop=threading.Event(); released=threading.Event(); received=[]
        plan=[dict(key=str(i),model='test') for i in range(8)]
        def worker(b):
            if b['key']=='0':
                if not released.wait(3): raise RuntimeError('other slots did not progress')
            return b['key']
        def accept(b, info):
            received.append(info)
            # Release only once every other result has been accepted; thread
            # scheduling need not deliver batch 7 after batches 1–6.
            if len(received)==7: released.set()
        self.assertEqual(e.concurrent_fetch(plan,4,worker,accept,stop),[])
        self.assertEqual(sorted(received),list('01234567'))
        self.assertEqual(received[-1],'0')

    def test_failed_slots_retire_and_remaining_slot_continues(self):
        import threading
        stop=threading.Event(); accepted=[]; called=[]
        plan=[dict(key=str(i),model='test') for i in range(6)]
        def worker(b):
            called.append(b['key'])
            if b['key'] in ('0','1'): raise RuntimeError('queued timeout')
            return b['key']
        failures=e.concurrent_fetch(plan,3,worker,lambda b,x:accepted.append(x),stop)
        self.assertEqual({f['batch'] for f in failures},{'0','1'})
        self.assertEqual(sorted(called),list('012345'))
        self.assertEqual(sorted(accepted),list('2345'))

    def test_all_failed_slots_leave_remaining_batches_unscheduled(self):
        import threading
        called=[]
        def worker(b):
            called.append(b['key']); raise RuntimeError('server pending')
        plan=[dict(key=str(i),model='test') for i in range(6)]
        failures=e.concurrent_fetch(plan,2,worker,lambda b,x:None,threading.Event())
        self.assertEqual(sorted(called),['0','1'])
        self.assertEqual(len(failures),2)

    def test_saved_job_is_reused_and_not_posted(self):
        import threading, tempfile
        from pathlib import Path
        from unittest.mock import Mock
        b=next(e.batches(['GFDL-ESM4'],['ssp370']))
        url=p.API+'/existing'
        job=dict(status='finished',job_url=url,file_url=p.API+'/output/test.zip')
        with tempfile.TemporaryDirectory() as d:
            folder=Path(d)
            e.atomic_json(folder/'job.json',dict(request=b['request'],response=dict(status='queued',job_url=url)))
            session=Mock(); session.get.return_value.status_code=200; session.get.return_value.json.return_value=job
            self.assertEqual(e.get_job(session,b,folder,threading.Event(),30,180),job)
            session.post.assert_not_called()
            self.assertEqual(e.read_json(folder/'job.json')['response'],job)

    def test_pending_timeout_retains_job(self):
        import threading, tempfile
        from pathlib import Path
        from unittest.mock import Mock, patch
        b=next(e.batches(['GFDL-ESM4'],['ssp370']))
        job=dict(status='queued',job_url=p.API+'/existing')
        with tempfile.TemporaryDirectory() as d:
            folder=Path(d); session=Mock(); session.post.return_value.json.return_value=job
            with patch.object(e.time,'monotonic',side_effect=[0,61]):
                with self.assertRaisesRegex(RuntimeError,'still pending'):
                    e.get_job(session,b,folder,threading.Event(),30,1)
            self.assertEqual(e.read_json(folder/'job.json')['response'],job)
            session.get.assert_not_called()

    def test_saved_get_error_does_not_submit_duplicate(self):
        import threading, tempfile
        from pathlib import Path
        from unittest.mock import Mock
        b=next(e.batches(['GFDL-ESM4'],['ssp370']))
        with tempfile.TemporaryDirectory() as d:
            folder=Path(d); job=dict(status='queued',job_url=p.API+'/existing')
            e.atomic_json(folder/'job.json',dict(request=b['request'],response=job))
            session=Mock(); session.get.side_effect=RuntimeError('connection failed')
            with self.assertRaisesRegex(RuntimeError,'connection failed'):
                e.get_job(session,b,folder,threading.Event(),30,180)
            session.post.assert_not_called()
            self.assertEqual(e.read_json(folder/'job.json')['response'],job)
