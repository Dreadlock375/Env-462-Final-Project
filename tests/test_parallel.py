import threading
import time
import unittest
from unittest.mock import patch
from karakoram import parallel as p

class ParallelTests(unittest.TestCase):
    def test_auto_physical_and_manual_smt(self):
        with patch.object(p,'cpu_counts',return_value=(8,4)), patch.object(p,'available_mib',return_value=8192):
            self.assertEqual(p.plan('auto',6).workers,4)
            self.assertEqual(p.plan('8',8).workers,8)
            self.assertEqual(p.plan('auto',2).workers,2)
            self.assertEqual(p.plan('auto',0).workers,0)
            with self.assertRaises(ValueError): p.plan('9',8)
    def test_memory_cap(self):
        with patch.object(p,'cpu_counts',return_value=(8,4)), patch.object(p,'available_mib',return_value=3600):
            self.assertEqual(p.plan('auto',6).workers,2)
        with patch.object(p,'cpu_counts',return_value=(8,4)), patch.object(p,'available_mib',return_value=2000):
            with self.assertRaises(RuntimeError): p.plan('auto',1)
    def test_thread_limits(self):
        self.assertTrue(all(p.child_env()[k]=='1' for k in p.THREAD_ENV))
    def test_concurrent_and_ordered(self):
        tasks={'a':1,'b':2,'c':3,'d':4}; barrier=threading.Barrier(2)
        def work(name,value):
            barrier.wait(timeout=5)
            return value*2
        plan=p.Plan('2',2,4,8,4,8192,768,2048)
        self.assertEqual(list(p.run_batch(tasks,work,plan).items()),[('a',2),('b',4),('c',6),('d',8)])
    def test_stop_on_failure(self):
        seen=[]
        def work(name,value):
            seen.append(name)
            raise ValueError('failure')
        with self.assertRaisesRegex(RuntimeError,'Batch failed: a'):
            p.run_batch({'a':1,'b':2},work,p.Plan('1',1,2,8,4,8192,768,2048))
        self.assertEqual(seen,['a'])
