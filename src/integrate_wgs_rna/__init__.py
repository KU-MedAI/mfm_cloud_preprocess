"""Integrated WGS/RNA preprocessing utilities."""


from importlib.util import find_spec

# 미설치 VM의 자원 점검은 NumPy 없이 실행하며, 설치 후에는 기존 코덱을 등록함.
if find_spec('numpy') is not None and find_spec('numcodecs') is not None:
    from . import pileup_codec
