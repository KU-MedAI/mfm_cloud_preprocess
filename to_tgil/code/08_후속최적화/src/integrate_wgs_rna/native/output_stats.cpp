// 출력 QC의 flagstat·HP/XU/OD/NM 집계를 같은 HTSlib 해독에서 수행함.
#include <htslib/sam.h>
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <sys/resource.h>

struct CompatibleTagRequired : std::runtime_error {
    using std::runtime_error::runtime_error;
};

static uint8_t* aux(bam1_t* read, const char* tag) {
    errno = 0;
    auto* value = bam_aux_get(read, tag);
    if (!value && errno && errno != ENOENT)
        throw std::runtime_error("출력 QC aux 태그 손상");
    return value;
}

static int64_t integer(uint8_t* value) {
    if (!*value || !std::strchr("cCsSiI", *value))
        throw CompatibleTagRequired("비정수 aux는 기존 Python 의미로 검사함");
    return bam_aux2i(value);
}

int main(int argc, char** argv) {
    try {
        if (argc < 5) throw std::runtime_error("output_stats input reference|- decode index|- [regions...]");
        const int decode = std::stoi(argv[3]);
        if (decode < 0) throw std::runtime_error("음수 decode thread");
        std::unique_ptr<samFile, decltype(&hts_close)> in(sam_open(argv[1], "r"), hts_close);
        if (!in) throw std::runtime_error("출력 QC 입력 열기 실패");
        const int eof = hts_check_EOF(in.get());
        if (eof == 0 || eof == -1) throw std::runtime_error("출력 QC EOF 검사 실패");
        if (std::strcmp(argv[2], "-") && hts_set_fai_filename(in.get(), argv[2]) < 0)
            throw std::runtime_error("출력 QC reference 설정 실패");
        if (decode && hts_set_threads(in.get(), decode) < 0)
            throw std::runtime_error("출력 QC decode thread 설정 실패");
        std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> header(sam_hdr_read(in.get()), sam_hdr_destroy);
        std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), bam_destroy1);
        if (!header || !read) throw std::runtime_error("출력 QC 헤더/레코드 초기화 실패");
        std::array<int64_t, 16> counts{};
        std::array<std::array<int64_t, 16>, 2> flags{};
        auto count = [&] {
            const auto& c = read->core;
            const auto f = c.flag;
            const bool primary = !(f & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY));
            const bool mapped = !(f & BAM_FUNMAP);
            auto& group = flags[bool(f & BAM_FQCFAIL)];
            ++group[0]; group[1] += primary;
            group[2] += bool(f & BAM_FSECONDARY);
            group[3] += !(f & BAM_FSECONDARY) && bool(f & BAM_FSUPPLEMENTARY);
            group[4] += bool(f & BAM_FDUP);
            group[5] += primary && bool(f & BAM_FDUP);
            group[6] += mapped; group[7] += primary && mapped;
            if (primary && (f & BAM_FPAIRED)) {
                ++group[8]; group[9] += bool(f & BAM_FREAD1); group[10] += bool(f & BAM_FREAD2);
                group[11] += bool(f & BAM_FPROPER_PAIR) && mapped;
                if (mapped && !(f & BAM_FMUNMAP)) {
                    ++group[12]; group[14] += c.tid != c.mtid;
                    group[15] += c.tid != c.mtid && c.qual >= 5;
                } else if (mapped && (f & BAM_FMUNMAP)) ++group[13];
            }
            if (f & BAM_FSECONDARY) { ++counts[1]; return; }
            if (f & BAM_FSUPPLEMENTARY) { ++counts[2]; return; }
            ++counts[0]; counts[3] += bool(f & BAM_FPAIRED);
            counts[4] += bool(f & BAM_FPROPER_PAIR); counts[5] += bool(f & BAM_FDUP);
            counts[6] += aux(read.get(), "OD") != nullptr;
            auto* xu = aux(read.get(), "XU");
            if (xu && integer(xu) == 1) { ++counts[12]; counts[13] += mapped; }
            else {
                ++counts[7]; counts[8] += mapped;
                auto* hp = aux(read.get(), "HP");
                const auto value = hp ? integer(hp) : 0;
                ++counts[value == 1 ? 9 : value == 2 ? 10 : 11];
            }
            if (mapped) {
                auto* nm = aux(read.get(), "NM");
                if (nm) counts[14] += integer(nm);
                counts[15] += c.l_qseq;
            }
        };
        int status;
        if (argc == 5) {
            while ((status = sam_read1(in.get(), header.get(), read.get())) >= 0) count();
            if (status < -1) throw std::runtime_error("출력 QC 본문 해독 실패");
        } else {
            const char* index_file = std::strcmp(argv[4], "-") ? argv[4] : nullptr;
            std::unique_ptr<hts_idx_t, decltype(&hts_idx_destroy)> index(sam_index_load2(in.get(), argv[1], index_file), hts_idx_destroy);
            if (!index) throw std::runtime_error("출력 QC 인덱스 열기 실패");
            for (int i = 5; i < argc; ++i) {
                std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_querys(index.get(), header.get(), argv[i]), hts_itr_destroy);
                if (!iter) throw std::runtime_error("출력 QC region 조회 실패");
                while ((status = sam_itr_next(in.get(), iter.get(), read.get())) >= 0) count();
                if (status < -1) throw std::runtime_error("출력 QC region 해독 실패");
            }
        }
        if (hts_close(in.release()) != 0) throw std::runtime_error("출력 QC 닫기 실패");
        const char* names[] = {"primary", "secondary", "supplementary", "paired_primary",
            "proper_pair_primary", "duplicate_primary", "od_tag_primary", "routed_primary",
            "routed_mapped", "routed_hp1", "routed_hp2", "routed_untagged", "rescue_primary",
            "rescue_mapped", "nm_sum", "mapped_bp"};
        const char* flag_names[] = {"total", "primary", "secondary", "supplementary", "duplicates",
            "primary_duplicates", "mapped", "primary_mapped", "paired", "read1", "read2",
            "properly_paired", "self_mate_mapped", "singletons", "different_chr", "different_chr_mapq5"};
        std::cout << "{\"counts\":{";
        for (size_t i = 0; i < counts.size(); ++i)
            std::cout << (i ? "," : "") << '"' << names[i] << "\":" << counts[i];
        std::cout << "},\"flagstat\":{";
        for (int g = 0; g < 2; ++g) {
            std::cout << (g ? ",\"failed\":{" : "\"passed\":{");
            for (size_t i = 0; i < flags[g].size(); ++i)
                std::cout << (i ? "," : "") << '"' << flag_names[i] << "\":" << flags[g][i];
            std::cout << '}';
        }
        struct rusage usage{}; getrusage(RUSAGE_SELF, &usage);
        const double cpu = usage.ru_utime.tv_sec + usage.ru_utime.tv_usec / 1e6
                         + usage.ru_stime.tv_sec + usage.ru_stime.tv_usec / 1e6;
        std::cout << "},\"execution\":{\"cpu_seconds\":" << cpu
                  << ",\"peak_rss_bytes\":" << uint64_t(usage.ru_maxrss) * 1024 << "}}\n";
        return 0;
    } catch (const CompatibleTagRequired& error) {
        std::cerr << error.what() << '\n'; return 75;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n'; return 1;
    }
}
