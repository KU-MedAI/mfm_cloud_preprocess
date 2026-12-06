"""NAS8대 일괄 명령의 계속 진행·9번 차단을 실제Bash와 가짜SSH로 검사함."""
import os
from pathlib import Path
import subprocess

import pytest

ROOT=Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('fail',[False,True])
def test_all_eight_are_attempted_and_failed_auth_does_not_stop_others(tmp_path,fail):
    sources=tmp_path/'sources.tsv'
    text=(ROOT/'examples/azure_nas/sources.tsv').read_text().replace('node_04\t\t','node_04\t4.190.162.16\t')
    sources.write_text(text)
    key=tmp_path/'key';key.write_text('fixture');key.chmod(0o600)
    log=tmp_path/'calls'
    function='() { printf "%s\\n" "$*" >> "$TEST_CALLS"; if [[ $TEST_FAIL == 1 && "$*" == *40.82.144.69* ]]; then return 1; fi; }'
    result=subprocess.run(['bash',str(ROOT/'scripts/boost_azure_all.sh'),str(sources),str(key)],
        env=dict(os.environ,**{'BASH_FUNC_ssh%%':function,'TEST_CALLS':str(log),'TEST_FAIL':str(int(fail))}),
        text=True,capture_output=True,timeout=30)
    assert result.returncode==int(fail),result.stderr
    lines=log.read_text().splitlines()
    assert len(lines)==8
    assert all('BatchMode=yes' in line and 'ConnectTimeout=10' in line for line in lines)
    assert all('boost_azure_downloads.sh' in line for line in lines)
    assert ('7/8' if fail else '8/8') in result.stdout
    assert '130.33.113.232' not in log.read_text()


def test_ninth_node_is_rejected_before_any_ssh(tmp_path):
    sources=tmp_path/'sources.tsv'
    sources.write_text((ROOT/'examples/azure_nas/sources.tsv').read_text()+'node_09\t130.33.113.232\tazureuser\t22\n')
    key=tmp_path/'key';key.write_text('fixture');key.chmod(0o600)
    result=subprocess.run(['bash',str(ROOT/'scripts/boost_azure_all.sh'),str(sources),str(key)],
        env=dict(os.environ,**{'BASH_FUNC_ssh%%':'() { exit 99; }'}),text=True,capture_output=True,timeout=30)
    assert result.returncode not in (0,99)
    assert 'node_01~node_08' in result.stderr
