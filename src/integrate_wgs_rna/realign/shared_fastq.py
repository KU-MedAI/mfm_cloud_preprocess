"""한 번 해독한 동일 FASTQ를 bounded FIFO로 두 CPU HAP 정렬에 전달함."""
from pathlib import Path
from threading import Event,Lock,Thread,current_thread,main_thread
import os,signal,subprocess,sys,tempfile,time

from ..gpu_stream_inputs import _Mirror
from ..memory_policy import GIB
from .align_resources import _fixed_cpu_ids
from .gpu_prepare_overlap import stop_group
from .phases import _atomic
from .prepared_cache import fingerprint

BLOCK=1<<20
QUEUE_BLOCKS=32
# 두 큐64MiB와 전송 중 블록·파이프 여유를 함께 보호한다.
MEMORY_BYTES=128<<20


def eligible(config,sample,prepared,needs,phase):
    env=os.environ
    if (phase is None or phase.total!=16 or config.dry_run or config.overwrite or config.jobs!=1 or config.hap_jobs!=2
            or config.platform.lower()!='illumina' or config.illumina_aligner!='bwa-mem2'
            or config.read_routing_policy!='all_to_both' or config.fastq_threads!=2
            or env.get('MFM_WGS_BACKEND','cpu')!='cpu' or env.get('WGS_AUTO_THREADS','1')!='1'
            or env.get('MFM_WGS_CPU_BALANCE','auto')!='auto'
            or not all(env.get(key)=='auto' for key in ['MFM_WGS_ALIGN_REQUESTED','MFM_WGS_SORT_REQUESTED',
                                                      'MFM_WGS_HAP_REQUESTED','MFM_WGS_ROUTE_REQUESTED'])
            or not all(needs.get(h) for h in (1,2)) or current_thread() is not main_thread()
            or _fixed_cpu_ids(env,16) is None):return False
    first=prepared.get(1)
    if first is None or first is not prepared.get(2) or not first.name_collated:return False
    for hap in (1,2):
        prefix=config.output_prefix.format(sample=sample,hap=hap,haplotype=f'HAP{hap}')
        if (config.output_root/sample/config.realigned_subdir/f'HAP{hap}'/f'{prefix}.{config.output_format}').exists():return False
    # 제거되는 두 번째 BGZF decoder/I/O의 768MiB 예약 안에서 128MiB를 사용함.
    return (config.fastq_threads+1)*(GIB//4)>=MEMORY_BYTES


class SharedFastq:
    def __init__(self,config,sample,source,work,logs):
        self.config=config;self.sample=sample;self.source_path=Path(source);self.work=Path(work);self.logs=Path(logs)
        self.stop=Event();self.done=Event();self.lock=Lock();self.error=None;self.aborting=False
        self.source=None;self.thread=None;self.directory=None;self.log=None;self.mirrors=[]
        self.children={};self.accepted=set();self.handlers={};self.bytes=0;self.queue_peak=0
        self.metrics_path=self.logs/f'{sample}.shared_fastq.json';self.metrics={}

    def source_command(self):
        return [self.config.samtools_bin,'fastq','-@',str(self.config.fastq_threads),'-T','HP,PS,XU,OD',
                '-0','/dev/null','-s','/dev/null','-n','-o','-',str(self.source_path)]

    def __enter__(self):
        self.started=time.monotonic();self.source_stamp=fingerprint(self.source_path)
        def interrupted(signum,frame):raise InterruptedError('공유 FASTQ 중단: '+str(signum))
        if current_thread() is main_thread():
            for signum in (signal.SIGINT,signal.SIGTERM):self.handlers[signum]=signal.signal(signum,interrupted)
        try:
            self.directory=tempfile.TemporaryDirectory(prefix='shared_fastq.',dir=self.work)
            self.paths={h:Path(self.directory.name)/f'HAP{h}.fastq' for h in (1,2)}
            for path in self.paths.values():os.mkfifo(path,0o600)
            for h in (1,2):self.mirrors.append(_Mirror(self.paths[h],self.stop,queue_capacity=QUEUE_BLOCKS))
            self.log=(self.logs/f'{self.sample}.shared_fastq.err').open('wb')
            # 생성 도중 중단 신호가 와도 PID를 등록한 뒤 해당 그룹을 회수함.
            mask=signal.pthread_sigmask(signal.SIG_BLOCK,{signal.SIGINT,signal.SIGTERM})
            try:
                # native 도구에 부모의 임시 signal mask를 남기지 않고 같은 PID로 exec함.
                bootstrap=('import os,signal,sys;'
                    'signal.pthread_sigmask(signal.SIG_UNBLOCK,{signal.SIGINT,signal.SIGTERM});'
                    '[signal.signal(getattr(signal,n),signal.SIG_DFL) for n in ("SIGPIPE","SIGXFZ","SIGXFSZ") if hasattr(signal,n)];'
                    'os.execvp(sys.argv[1],sys.argv[1:])')
                self.source=subprocess.Popen([sys.executable,'-S','-c',bootstrap,*self.source_command()],
                    stdout=subprocess.PIPE,stderr=self.log,start_new_session=True)
                self.thread=Thread(target=self._feed,daemon=True);self.thread.start()
            finally:signal.pthread_sigmask(signal.SIG_SETMASK,mask)
            self.metrics=dict(status='running',source=str(self.source_path),producer_pid=self.source.pid,
                source_count=1,fastq_decode_threads=self.config.fastq_threads,source_logical_cpus=7,
                conservative_pipeline_cpu_upper=34,actual_cpu_budget=16,queue_capacity_bytes=2*QUEUE_BLOCKS*BLOCK,
                memory_upper_bytes=MEMORY_BYTES,memory_policy='두 큐64MiB와 전송 여유를128MiB로 보호함; 기존 두 번째 해독기 예약 안에 포함',started_at=time.time())
            _atomic(self.metrics_path,self.metrics)
            return self
        except BaseException as error:
            self.abort(error);self.close();raise

    def _feed(self):
        try:
            while chunk:=self.source.stdout.read(BLOCK):
                for mirror in self.mirrors:mirror.write(chunk)
                self.bytes+=len(chunk);self.queue_peak=max(self.queue_peak,sum(m.queue.qsize() for m in self.mirrors))
            self.source.stdout.close()
            code=self.source.wait()
            if code:raise RuntimeError('공유 FASTQ 생산자 실패: '+str(code))
            for mirror in self.mirrors:mirror.finish()
            if fingerprint(self.source_path)!=self.source_stamp:raise RuntimeError('공유 FASTQ 생성 중 준비 BAM 변경')
        except BaseException as error:self.abort(error)
        finally:self.done.set()

    def check(self):
        if self.error is not None:raise RuntimeError('공유 FASTQ 실패: '+self.error)

    def run(self,hap,command,env):
        with self.lock:
            self.check()
            if hap in self.children or hap in self.accepted:raise RuntimeError('HAP 소비자 중복 시작')
            child=subprocess.Popen(command,env=env,start_new_session=True)
            self.children[hap]=child
        try:
            while child.poll() is None:self.check();self.stop.wait(.05)
            # 생산자 오류로 소비자를 회수한 경우 최초 오류를 우선 전달한다.
            self.check()
            if child.returncode:raise subprocess.CalledProcessError(child.returncode,command)
            # 같은 FASTQ의 전량 공급 성공을 확인하기 전에는 PART를 게시하지 않음.
            while not self.done.wait(.05):self.check()
            self.check()
            with self.lock:self.accepted.add(hap)
        except BaseException as error:self.abort(error);raise
        finally:
            child.wait()
            with self.lock:self.children.pop(hap,None)

    def check_consumed(self,hap):
        self.check()
        if hap not in self.accepted:raise RuntimeError('공유 FASTQ를 읽지 않고 HAP 계산이 종료됨')

    def abort(self,error=None):
        with self.lock:
            if self.error is None:self.error=str(error) if error is not None else '공유 FASTQ 취소'
            self.stop.set()
            if self.aborting:return
            self.aborting=True
            children=[*self.children.values(),*([self.source] if self.source is not None else [])]
        for child in children:
            stop_group(child.pid);child.wait()

    def finish(self):
        if self.accepted!={1,2}:raise RuntimeError('공유 FASTQ 양쪽 HAP 완료 근거 없음')
        self.thread.join();self.check()

    def close(self):
        try:
            if self.thread is None or self.thread.is_alive() or self.children:self.abort()
            self.stop.set()
            if self.thread is not None and self.thread.ident is not None:self.thread.join(timeout=5)
            for mirror in self.mirrors:mirror.thread.join(timeout=5)
            if (self.thread is not None and self.thread.is_alive()) or any(m.thread.is_alive() for m in self.mirrors):
                raise RuntimeError('공유 FASTQ 공급 스레드 회수 실패')
            if self.source is not None and self.source.stdout is not None:self.source.stdout.close()
            if self.log is not None:self.log.close()
            if self.directory is not None:self.directory.cleanup()
            self.metrics.update(status='pass' if self.error is None else 'failed',bytes_per_hap=self.bytes,
                accepted_haps=sorted(self.accepted),queue_blocks_observed=self.queue_peak,error=self.error,
                elapsed_seconds=time.monotonic()-self.started)
            _atomic(self.metrics_path,self.metrics)
        finally:
            for signum,previous in self.handlers.items():signal.signal(signum,previous)

    def __exit__(self,kind,value,tb):
        try:
            if kind is None:self.finish()
            else:self.abort(value)
        except BaseException as error:
            self.abort(error);raise
        finally:self.close()
