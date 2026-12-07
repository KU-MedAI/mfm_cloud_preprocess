"""공유 저장소 관측 쓰기가 풀 잠금을 점유하지 않는지 확인함."""
from pathlib import Path
from contextlib import ExitStack
import fcntl
import importlib.util
import json
import os
import socket
import sys
import tempfile
import time
import unittest
from unittest.mock import patch,Mock
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
from integrate_wgs_rna.pool_observations import observation_path,prepare_observation,read_observation
from integrate_wgs_rna import memory_policy
spec=importlib.util.spec_from_file_location('observation_watchdog',ROOT/'scripts/resource_watchdog.py')
watch=importlib.util.module_from_spec(spec);spec.loader.exec_module(watch)


class ObservationTests(unittest.TestCase):
    def test_retry_ledger_writes_only_changes_and_retries_failed_write(self):
        from handoff.ready_queue import Scheduler
        obj=SimpleNamespace(ledger={'workers':{}},ledger_path=Path('ledger.json'),c=SimpleNamespace(save=Mock()))
        Scheduler.save(obj);Scheduler.save(obj)
        self.assertEqual(obj.c.save.call_count,1)
        obj.ledger['workers']['S']={'attempts':1}
        Scheduler.save(obj)
        self.assertEqual(obj.c.save.call_count,2)
        obj.ledger['workers']['S']['attempts']=2
        obj.c.save.side_effect=OSError('시험용 I/O 오류')
        with self.assertRaises(OSError):Scheduler.save(obj)
        obj.c.save.side_effect=None;Scheduler.save(obj)
        self.assertEqual(obj.c.save.call_count,4)

    def test_stale_live_watchdog_does_not_spawn_duplicates(self):
        from handoff.local_queue import Adapter
        with tempfile.TemporaryDirectory() as raw:
            obj=SimpleNamespace(root=ROOT,SHARED_CPU_POOL=Path(raw),BASE=Path(raw),cpus=68,
                config={"pipeline_env":{"MFM_RESOURCE_RESERVATIONS":"1"}})
            with patch('handoff.local_queue.read_observation',return_value={'pid':123,'updated':0}),patch('scripts.resource_watchdog.active_owner',return_value=True),patch('handoff.local_queue.subprocess.Popen') as start:
                Adapter.ensure_watchdog(obj);Adapter.ensure_watchdog(obj)
                start.assert_not_called()

    def test_booting_watchdog_is_kept_until_it_exits(self):
        from handoff.local_queue import Adapter
        with tempfile.TemporaryDirectory() as raw:
            obj=SimpleNamespace(root=ROOT,SHARED_CPU_POOL=Path(raw),BASE=Path(raw),cpus=68,
                config={"pipeline_env":{"MFM_RESOURCE_RESERVATIONS":"1"}})
            with patch('handoff.local_queue.read_observation',return_value={}),patch('scripts.resource_watchdog.active_owner',return_value=False),patch('handoff.local_queue.subprocess.Popen') as start:
                start.return_value.poll.return_value=None
                Adapter.ensure_watchdog(obj);Adapter.ensure_watchdog(obj)
                self.assertEqual(start.call_count,1)

    def test_local_pool_paths_are_unchanged(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw)
            self.assertEqual(observation_path(root,'memory_guard.json'),root/'memory_guard.json')

    def test_network_pool_uses_host_local_path_and_legacy_state(self):
        with tempfile.TemporaryDirectory() as raw, tempfile.TemporaryDirectory() as fast:
            root=Path(raw)
            (root/'memory_guard.json').write_text('{"last_stop":123}')
            def kind(path):return 'lustre' if str(path)==str(root) else 'tmpfs'
            with patch('integrate_wgs_rna.pool_observations.filesystem_type',side_effect=kind),patch.dict(os.environ,{'MFM_POOL_LOCAL_STATE_ROOT':fast}):
                target=prepare_observation(observation_path(root,'memory_guard.json'))
                self.assertNotEqual(target.parent,root)
                self.assertEqual(read_observation(root,'memory_guard.json')['last_stop'],123)
                target.write_text('{"last_stop":456}')
                self.assertEqual(read_observation(root,'memory_guard.json')['last_stop'],456)
                self.assertEqual(json.loads((root/'memory_guard.json').read_text())['last_stop'],123)
                with patch('integrate_wgs_rna.pool_observations.socket.gethostname',return_value='other-host'):
                    self.assertNotEqual(target,observation_path(root,'memory_guard.json'))

    def test_guard_retains_limit_and_stop_cooldown_on_local_cache(self):
        with tempfile.TemporaryDirectory() as raw,tempfile.TemporaryDirectory() as fast:
            root=Path(raw);(root/'leases').mkdir()
            (root/'leases/a.json').write_text(json.dumps(dict(child_pid=os.getpid(),sample='S',stage='12')))
            now=time.time();(root/'memory_guard.json').write_text(json.dumps({'last_stop':now-1}))
            def kind(path):return 'lustre' if str(path)==str(root) else 'tmpfs'
            with patch('integrate_wgs_rna.pool_observations.filesystem_type',side_effect=kind),patch.dict(os.environ,{'MFM_POOL_LOCAL_STATE_ROOT':fast}),patch.object(memory_policy,'process_rss',return_value={'a.json':100}),patch.object(memory_policy,'memory_limit',return_value=100),patch.object(memory_policy.os,'killpg') as kill:
                first=memory_policy.protect_pool_memory(root,force=True)
                self.assertEqual(first['limit_bytes'],100)
                self.assertEqual(first['action'],'continue');kill.assert_not_called()
                target=observation_path(root,'memory_guard.json')
                target.write_text(json.dumps({'last_stop':now-10}))
                second=memory_policy.protect_pool_memory(root,force=True)
                self.assertEqual(second['action'],'stop_largest_stage');kill.assert_called_once()

    def test_watchdog_publication_releases_pool_lock_and_owner_is_shared(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw)
            for name in ['leases','waiters']:(root/name).mkdir()
            original=watch.atomic_json
            publications=[]
            def write(path,value):
                if path.name=='watchdog.json':
                    with (root/'pool.lock').open('a') as lock:
                        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                    publications.append(path)
                original(path,value)
            with ExitStack() as stack:
                for name,value in [('pool_cpu_limit',68),('refresh_storage_capacity',None),('allocate',None),
                                   ('protect_pool_memory',{'rss_bytes':0,'action':'continue'}),
                                   ('memory_limit',1650000000000),('usable_memory',1485000000000),
                                   ('lend_idle_cpus',{'ready':False})]:
                    stack.enter_context(patch.object(watch,name,return_value=value))
                stack.enter_context(patch.object(watch.OBSERVER,'observe',return_value={'ready':False}))
                stack.enter_context(patch.object(watch,'atomic_json',side_effect=write))
                state=watch.tick(root,68,os.getpid(),exclusive=True)
            self.assertEqual(len(publications),1)
            owner=json.loads((root/'watchdog_owner.json').read_text())['watchdog_owner']
            self.assertEqual(owner,state['watchdog_owner'])
            owner['host']='another-host'
            (root/'watchdog_owner.json').write_text(json.dumps({'watchdog_owner':owner}))
            with patch.object(watch,'allocate') as allocate:
                self.assertIsNone(watch.tick(root,68,0,exclusive=True));allocate.assert_not_called()


if __name__=='__main__':unittest.main()
