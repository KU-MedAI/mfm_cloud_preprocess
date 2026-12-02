"""float32 원래 비트를 보존하는 pileup 사전 코덱. 독립 Zarr 읽기 전에 import함."""
import struct,zlib
import numpy as np
from numcodecs import Blosc,register_codec
from numcodecs.abc import Codec
from numcodecs.compat import ensure_ndarray,ndarray_copy

HEADER=struct.Struct('<8sBBII')
ENTRY=struct.Struct('<IBII')
MAGIC=b'MFMFD001'

class FloatDictionary(Codec):
    codec_id='mfm_float_dictionary_v1'

    def __init__(self,channels=36,level=5):
        if not 1<=channels<=255 or not 0<=level<=9:raise ValueError('코덱 설정 오류')
        self.channels=int(channels);self.level=int(level)
        self.codec=Blosc(cname='zstd',clevel=self.level,shuffle=Blosc.BITSHUFFLE)

    def get_config(self):
        return dict(id=self.codec_id,channels=self.channels,level=self.level)

    def encode(self,buf):
        source=ensure_ndarray(buf)
        if source.dtype!=np.dtype('<f4') or source.size%self.channels:raise ValueError('float32/채널 오류')
        array=np.asfortranarray(source).reshape((-1,self.channels),order='F')
        rows=array.shape[0]
        if not 1<=rows<=1048576:raise ValueError('사전 코덱은 최대1M chunk를 지원함')
        c_order=source.ndim > 1 and source.flags.c_contiguous and not source.flags.f_contiguous
        baseline=self.codec.encode(array);parts=[];size=0
        for i in range(self.channels):
            keys,_,inverse=np.unique(array[:,i].view(np.uint32),return_index=True,return_inverse=True)
            dtype=np.uint8 if len(keys)<=256 else (np.uint16 if len(keys)<=65536 else np.uint32)
            indices=inverse.astype(dtype);kb=self.codec.encode(keys);ib=self.codec.encode(indices)
            section=ENTRY.pack(len(keys),indices.dtype.itemsize,len(kb),len(ib))+kb+ib
            parts.append(section);size+=len(section)
            if size>=len(baseline):break
        if len(parts)==self.channels and size<len(baseline):mode=1;payload=b''.join(parts)
        else:mode=0;payload=baseline
        return HEADER.pack(MAGIC,mode+(2 if c_order else 0),self.channels,rows,zlib.crc32(payload))+payload

    def decode(self,buf,out=None):
        raw=memoryview(buf).cast('B')
        if len(raw)<HEADER.size:raise ValueError('사전 chunk 헤더 잘림')
        magic,mode,channels,rows,crc=HEADER.unpack_from(raw)
        payload=raw[HEADER.size:]
        if magic!=MAGIC or mode not in (0,1,2,3) or channels!=self.channels or not 1<=rows<=1048576:
            raise ValueError('사전 chunk 형식 오류')
        if zlib.crc32(payload)!=crc:raise ValueError('사전 chunk checksum 불일치')
        c_order=bool(mode & 2)
        mode=mode & 1
        if mode==0:
            data=self.codec.decode(payload)
            if len(data)!=rows*channels*4:raise ValueError('사전 원본 길이 오류')
            decoded=np.frombuffer(data,dtype='<f4').reshape((rows,channels),order='F')
        else:
            decoded=np.empty((rows,channels),dtype='<u4',order='F');offset=0
            for column in range(channels):
                if offset+ENTRY.size>len(payload):raise ValueError('사전 항목 헤더 잘림')
                count,itemsize,keysize,idsize=ENTRY.unpack_from(payload,offset);offset+=ENTRY.size
                if not 1<=count<=rows or itemsize not in (1,2,4) or offset+keysize+idsize>len(payload):
                    raise ValueError('사전 항목 길이 오류')
                keys=self.codec.decode(payload[offset:offset+keysize]);offset+=keysize
                indices=self.codec.decode(payload[offset:offset+idsize]);offset+=idsize
                if len(keys)!=count*4 or len(indices)!=rows*itemsize:raise ValueError('사전 복원 길이 오류')
                keys=np.frombuffer(keys,dtype='<u4');indices=np.frombuffer(indices,dtype='<u'+str(itemsize))
                if indices.max()>=count:raise ValueError('사전 인덱스 범위 오류')
                decoded[:,column]=keys[indices]
            if offset!=len(payload):raise ValueError('사전 chunk 잔여 바이트')
            decoded=decoded.view('<f4')
        if c_order:decoded=np.ascontiguousarray(decoded)
        return ndarray_copy(decoded,out)

register_codec(FloatDictionary)


class CorrelatedFloatDictionary(FloatDictionary):
    """앞 채널의 사전 ID와 실제 bit lookup을 재사용함. 수치 연산이나 양자화는 하지 않음."""
    codec_id = 'mfm_float_dictionary_v2'
    entry = struct.Struct('<hIBII')
    magic = b'MFMFD002'
    predictors = {4: 3, 32: 31, 33: 31, 34: 31}

    def __init__(self, channels=36, level=5, blocksize=0):
        super().__init__(channels=channels,level=level)
        if blocksize not in (0,1048576,4194304):raise ValueError('검증되지 않은 사전 blocksize')
        self.blocksize=int(blocksize)
        self.codec=Blosc(cname='zstd',clevel=self.level,shuffle=Blosc.BITSHUFFLE,blocksize=self.blocksize)

    def get_config(self):
        return dict(super().get_config(),blocksize=self.blocksize)

    def transcode_v1(self, buf):
        """기존 사전/ID를 재사용하여 전체 float tensor와 36회 unique 계산을 피함."""
        raw=memoryview(buf).cast('B')
        if len(raw)<HEADER.size:raise ValueError('기존 사전 헤더 잘림')
        magic,mode,channels,rows,crc=HEADER.unpack_from(raw);payload=raw[HEADER.size:]
        if magic!=MAGIC or mode not in (0,1,2,3) or channels!=self.channels or not 1<=rows<=1048576:
            raise ValueError('기존 사전 형식 오류')
        if zlib.crc32(payload)!=crc:raise ValueError('기존 사전 checksum 불일치')
        if not mode&1:
            decoded=self.codec.decode(payload)
            if len(decoded)!=rows*channels*4:raise ValueError('기존 원본 길이 오류')
            value=np.frombuffer(decoded,dtype='<f4').reshape((rows,channels),order='F')
            if mode&2:value=np.ascontiguousarray(value)
            return self.encode(value)
        entries=[];offset=0
        for column in range(channels):
            if offset+ENTRY.size>len(payload):raise ValueError('기존 사전 항목 잘림')
            count,itemsize,keysize,idsize=ENTRY.unpack_from(payload,offset);offset+=ENTRY.size
            if not 1<=count<=rows or itemsize not in (1,2,4) or offset+keysize+idsize>len(payload):
                raise ValueError('기존 사전 항목 범위 오류')
            kb=payload[offset:offset+keysize].tobytes();offset+=keysize
            ib=payload[offset:offset+idsize].tobytes();offset+=idsize
            entries.append((count,itemsize,kb,ib))
        if offset!=len(payload):raise ValueError('기존 사전 잔여 바이트')
        parts=[];cached={}
        for column,(count,itemsize,kb,ib) in enumerate(entries):
            if self.blocksize:
                keys=self.codec.decode(kb);ids=self.codec.decode(ib)
                if len(keys)!=count*4 or len(ids)!=rows*itemsize:raise ValueError('기존 사전 해독 길이 오류')
                kb=self.codec.encode(np.frombuffer(keys,dtype='<u4'))
                ib=self.codec.encode(np.frombuffer(ids,dtype='<u'+str(itemsize)))
            section=self.entry.pack(-1,count,itemsize,len(kb),len(ib))+kb+ib
            parent=self.predictors.get(column)
            if parent is not None:
                if parent not in cached:
                    pc,pi,pk,pb=entries[parent]
                    ids=self.codec.decode(pb)
                    if len(ids)!=rows*pi:raise ValueError('부모 사전 ID 길이 오류')
                    ids=np.frombuffer(ids,dtype='<u'+str(pi))
                    unique,first=np.unique(ids,return_index=True)
                    if len(unique)!=pc or not np.array_equal(unique,np.arange(pc)):
                        raise ValueError('부모 사전 ID 범위 오류')
                    cached[parent]=(ids,first,pc)
                parent_ids,first,pc=cached[parent]
                keys=self.codec.decode(kb);ids=self.codec.decode(ib)
                if len(keys)!=count*4 or len(ids)!=rows*itemsize:raise ValueError('기존 사전 해독 길이 오류')
                keys=np.frombuffer(keys,dtype='<u4');ids=np.frombuffer(ids,dtype='<u'+str(itemsize))
                if ids.max()>=count:raise ValueError('기존 사전 ID 범위 오류')
                values=keys[ids];mapping=values[first]
                mb=self.codec.encode(mapping);rb=self.codec.encode(np.bitwise_xor(values,mapping[parent_ids]))
                predicted=self.entry.pack(parent,pc,4,len(mb),len(rb))+mb+rb
                if len(predicted)<len(section):section=predicted
            parts.append(section)
        result=b''.join(parts)
        return HEADER.pack(self.magic,mode,channels,rows,zlib.crc32(result))+result

    def encode(self, buf):
        source = ensure_ndarray(buf)
        if source.dtype != np.dtype('<f4') or source.size % self.channels:
            raise ValueError('float32/채널 오류')
        array = np.asfortranarray(source).reshape((-1,self.channels),order='F')
        rows = array.shape[0]
        if not 1 <= rows <= 1048576:raise ValueError('사전 chunk 행 개수 오류')
        baseline = self.codec.encode(array)
        cached = {};parts=[];size=0
        for column in range(self.channels):
            raw = array[:,column].view('<u4')
            keys,first,inverse = np.unique(raw,return_index=True,return_inverse=True)
            dtype = np.uint8 if len(keys)<=256 else np.uint16 if len(keys)<=65536 else np.uint32
            indices = inverse.astype(dtype)
            kb,ib = self.codec.encode(keys),self.codec.encode(indices)
            section = self.entry.pack(-1,len(keys),indices.dtype.itemsize,len(kb),len(ib))+kb+ib
            if column in self.predictors.values():cached[column]=(first,indices,len(keys))
            parent = self.predictors.get(column)
            if parent is not None:
                positions,parent_ids,count = cached[parent]
                mapping = np.ascontiguousarray(raw[positions])
                residual = np.bitwise_xor(raw,mapping[parent_ids])
                mb,rb = self.codec.encode(mapping),self.codec.encode(residual)
                predicted = self.entry.pack(parent,count,4,len(mb),len(rb))+mb+rb
                if len(predicted)<len(section):section=predicted
            parts.append(section);size+=len(section)
            if size>=len(baseline):break
        if len(parts)==self.channels and size<len(baseline):mode=1;payload=b''.join(parts)
        else:mode=0;payload=baseline
        if source.ndim>1 and source.flags.c_contiguous and not source.flags.f_contiguous:mode+=2
        return HEADER.pack(self.magic,mode,self.channels,rows,zlib.crc32(payload))+payload

    def decode(self, buf, out=None):
        raw=memoryview(buf).cast('B')
        if len(raw)<HEADER.size:raise ValueError('사전 chunk 헤더 잘림')
        magic,mode,channels,rows,crc=HEADER.unpack_from(raw);payload=raw[HEADER.size:]
        if magic!=self.magic or mode not in (0,1,2,3) or channels!=self.channels or not 1<=rows<=1048576:
            raise ValueError('사전 chunk 형식 오류')
        if zlib.crc32(payload)!=crc:raise ValueError('사전 chunk checksum 불일치')
        c_order=bool(mode&2)
        if not mode&1:
            data=self.codec.decode(payload)
            if len(data)!=rows*channels*4:raise ValueError('사전 원본 길이 오류')
            decoded=np.frombuffer(data,dtype='<f4').reshape((rows,channels),order='F')
        else:
            decoded=np.empty((rows,channels),dtype='<u4',order='F');offset=0;cached={}
            for column in range(channels):
                if offset+self.entry.size>len(payload):raise ValueError('사전 항목 헤더 잘림')
                parent,count,itemsize,keysize,idsize=self.entry.unpack_from(payload,offset);offset+=self.entry.size
                if not 1<=count<=rows or itemsize not in (1,2,4) or not -1<=parent<column or offset+keysize+idsize>len(payload):
                    raise ValueError('사전 항목 길이/의존 순서 오류')
                keys=self.codec.decode(payload[offset:offset+keysize]);offset+=keysize
                indices=self.codec.decode(payload[offset:offset+idsize]);offset+=idsize
                if len(keys)!=count*4 or len(indices)!=rows*itemsize:raise ValueError('사전 복원 길이 오류')
                keys=np.frombuffer(keys,dtype='<u4');indices=np.frombuffer(indices,dtype='<u'+str(itemsize))
                if parent==-1:
                    if indices.max()>=count:raise ValueError('사전 인덱스 범위 오류')
                    decoded[:,column]=keys[indices]
                    if column in self.predictors.values():cached[column]=(indices,count)
                else:
                    if itemsize!=4:raise ValueError('사전 residual 형식 오류')
                    if parent not in cached:
                        parent_keys,parent_ids=np.unique(decoded[:,parent],return_inverse=True)
                        cached[parent]=(parent_ids,len(parent_keys))
                    parent_ids,parent_count=cached[parent]
                    if parent_count!=count:raise ValueError('사전 lookup 크기 오류')
                    decoded[:,column]=np.bitwise_xor(keys[parent_ids],indices)
            if offset!=len(payload):raise ValueError('사전 chunk 잔여 바이트')
            decoded=decoded.view('<f4')
        if c_order:decoded=np.ascontiguousarray(decoded)
        return ndarray_copy(decoded,out)


register_codec(CorrelatedFloatDictionary)
