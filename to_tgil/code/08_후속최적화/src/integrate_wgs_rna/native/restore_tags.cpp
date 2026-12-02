// 정렬 순서와 모든 read 필드를 보존하며 기존 RG/OD 복원만 수행함.
#include <htslib/sam.h>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <cstring>
#include <cctype>
#include <string_view>
#include <vector>

// SAM을 재직렬화하지 않고 Python 경로와 같은 OD=1/FLAG 변경만 수행함.
static std::string decimal(std::string_view value) {
  while(!value.empty()&&std::isspace((unsigned char)value.front()))value.remove_prefix(1);
  while(!value.empty()&&std::isspace((unsigned char)value.back()))value.remove_suffix(1);
  bool negative=false;
  if(!value.empty()&&(value.front()=='+'||value.front()=='-')) {
    negative=value.front()=='-';value.remove_prefix(1);
  }
  std::string digits;bool previous_digit=false;
  for(size_t i=0;i<value.size();++i) {
    const char c=value[i];
    if(c>='0'&&c<='9'){digits.push_back(c);previous_digit=true;}
    else if(c=='_'&&previous_digit&&i+1<value.size()&&value[i+1]>='0'&&value[i+1]<='9')previous_digit=false;
    else throw std::runtime_error("invalid integer in SAM OD/FLAG");
  }
  if(digits.empty()||!previous_digit)throw std::runtime_error("missing integer in SAM OD/FLAG");
  auto first=digits.find_first_not_of('0');
  if(first==std::string::npos)return "0";
  digits.erase(0,first);
  return negative?"-"+digits:digits;
}

static int restore_sam(const char* mode) {
  if(std::strcmp(mode,"preserve_source")&&std::strcmp(mode,"none")) {
    std::cerr<<"invalid SAM duplicate mode\n";return 2;
  }
  std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
  uint64_t records=0,od_records=0,restored=0;bool header=true;
  std::string line,output;line.reserve(8192);output.reserve(8192);
  std::vector<std::string_view> fields;fields.reserve(32);
  std::vector<unsigned char> removed;
  try {
    while(std::getline(std::cin,line)) {
      const bool newline=!std::cin.eof();
      if(header&&!line.empty()&&line[0]=='@') {
        std::cout.write(line.data(),line.size());if(newline)std::cout.put('\n');
        if(!std::cout)throw std::runtime_error("SAM output write failed");
        continue;
      }
      header=false;++records;
      if(line.find("\tOD:")==std::string::npos) {
        std::cout.write(line.data(),line.size());if(newline)std::cout.put('\n');
      } else {
        const bool crlf=newline&&!line.empty()&&line.back()=='\r';
        const size_t length=line.size()-size_t(crlf);
        const std::string_view body(line.data(),length);fields.clear();
        for(size_t start=0;;) {
          const size_t end=body.find('\t',start);
          fields.emplace_back(body.substr(start,end==std::string_view::npos?end:end-start));
          if(end==std::string_view::npos)break;
          start=end+1;
        }
        if(fields.size()<11)throw std::runtime_error("SAM record has fewer than 11 fields");
        removed.assign(fields.size(),0);bool carried=false;
        for(size_t i=11;i<fields.size();++i) {
          const auto field=fields[i];
          if(field.substr(0,3)!="OD:")continue;
          const auto colon=field.find(':',3);
          if(colon==std::string_view::npos)throw std::runtime_error("invalid SAM OD tag");
          if(decimal(field.substr(colon+1))=="1"){removed[i]=1;carried=true;}
        }
        std::string flag;
        if(carried) {
          ++od_records;
          if(!std::strcmp(mode,"preserve_source")) {
            flag=std::to_string(std::stoll(decimal(fields[1]))|1024LL);
            fields[1]=flag;++restored;
          }
        }
        output.clear();bool first=true;
        for(size_t i=0;i<fields.size();++i) {
          if(removed[i])continue;
          if(!first)output.push_back('\t');first=false;
          output.append(fields[i].data(),fields[i].size());
        }
        if(crlf)output.push_back('\r');
        std::cout.write(output.data(),output.size());if(newline)std::cout.put('\n');
      }
      if(!std::cout)throw std::runtime_error("SAM output write failed");
    }
    if(std::cin.bad())throw std::runtime_error("SAM input read failed");
    std::cout.flush();if(!std::cout)throw std::runtime_error("SAM output flush failed");
    std::cerr<<"{\"records\":"<<records<<",\"od_records\":"<<od_records
             <<",\"duplicate_flags_restored\":"<<restored<<"}\n";
    return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

int main(int argc,char**argv) {
  if(argc==3&&!std::strcmp(argv[1],"--sam-stream"))return restore_sam(argv[2]);
  if(argc!=8){std::cerr<<"input output header rg mode output_format decode_threads\n";return 2;}
  samFile *in=nullptr,*out=nullptr;sam_hdr_t *old=nullptr,*header=nullptr;bam1_t *b=nullptr;int result=1;
  try {
    in=sam_open(argv[1],"rb");if(!in)throw std::runtime_error("input open failed");
    const int threads=std::stoi(argv[7]);if(threads<0)throw std::runtime_error("invalid decode threads");
    if(threads&&hts_set_threads(in,threads)<0)throw std::runtime_error("decode pool failed");
    old=sam_hdr_read(in);if(!old)throw std::runtime_error("input header failed");
    std::ifstream f(argv[3]);std::string text((std::istreambuf_iterator<char>(f)),{});
    header=sam_hdr_parse(text.size(),text.c_str());if(!header)throw std::runtime_error("target header failed");
    out=sam_open(argv[2],argv[6]);if(!out||sam_hdr_write(out,header)<0)throw std::runtime_error("output header failed");
    b=bam_init1();if(!b)throw std::bad_alloc();int status;uint64_t records=0;
    while((status=sam_read1(in,old,b))>=0) {
      uint8_t *rg=bam_aux_get(b,"RG");if(rg&&bam_aux_del(b,rg)<0)throw std::runtime_error("RG remove failed");
      if(bam_aux_append(b,"RG",'Z',std::strlen(argv[4])+1,(const uint8_t*)argv[4])<0)throw std::runtime_error("RG append failed");
      if(std::strcmp(argv[5],"unset")) {
        uint8_t *od=bam_aux_get(b,"OD");
        if(od){
          if(!std::strchr("cCsSiI",*od))throw std::runtime_error("OD must be integer");
          if(bam_aux2i(od)==1&&!std::strcmp(argv[5],"preserve_source"))b->core.flag|=BAM_FDUP;
          if(bam_aux_del(b,od)<0)throw std::runtime_error("OD remove failed");
        }
      }
      if(sam_write1(out,header,b)<0)throw std::runtime_error("record write failed");
      ++records;
    }
    if(status<-1)throw std::runtime_error("truncated or corrupt input");
    if(sam_close(out)<0){out=nullptr;throw std::runtime_error("output close failed");}out=nullptr;result=0;
    std::cerr<<"MFM_RESTORE_RECORDS="<<records<<'\n';
  }catch(const std::exception&e){std::cerr<<e.what()<<'\n';}
  if(b)bam_destroy1(b);if(old)sam_hdr_destroy(old);if(header)sam_hdr_destroy(header);
  if(in&&sam_close(in)<0)result=1;if(out)sam_close(out);return result;
}
