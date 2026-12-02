// Illumina 입력의 기존 routing과 첫 R1/R2 집계를 SAM 문자열 없이 수행함.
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

struct CompatibleTagRequired : std::runtime_error { using std::runtime_error::runtime_error; };
using Bam = std::unique_ptr<bam1_t, decltype(&bam_destroy1)>;

static uint8_t* aux(bam1_t* read, const char* tag) {
    errno = 0;
    auto* value = bam_aux_get(read, tag);
    if (!value && errno && errno != ENOENT) throw std::runtime_error("입력 aux 태그 손상");
    return value;
}

static int64_t integer(uint8_t* value) {
    if (!*value || !std::strchr("cCsSiI", *value))
        throw CompatibleTagRequired("비정수 aux는 기존 Python 의미로 처리함");
    return bam_aux2i(value);
}

static int hp(bam1_t* read) {
    auto* value = aux(read, "HP");
    const auto n = value ? integer(value) : 0;
    return n == 1 ? 1 : n == 2 ? 2 : 0;
}

static bool one(bam1_t* read, const char* tag) {
    auto* value = aux(read, tag);
    return value && integer(value) == 1;
}

static void replace_one(bam1_t* read, const char* tag) {
    auto* value = aux(read, tag);
    if (value && bam_aux_del(read, value) < 0) throw std::runtime_error("입력 태그 교체 실패");
    if (bam_aux_update_int(read, tag, 1) < 0) throw std::runtime_error("입력 태그 기록 실패");
}

template<size_t N> static void result(const std::array<int64_t, N>& counts, int threads) {
    struct rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    const double cpu = usage.ru_utime.tv_sec + usage.ru_utime.tv_usec / 1e6
                     + usage.ru_stime.tv_sec + usage.ru_stime.tv_usec / 1e6;
    std::cout << "{\"counts\":[";
    for (size_t i = 0; i < N; ++i) std::cout << (i ? "," : "") << counts[i];
    std::cout << "],\"execution\":{\"cpu_seconds\":" << cpu
              << ",\"peak_rss_bytes\":" << uint64_t(usage.ru_maxrss) * 1024
              << ",\"native_threads\":" << threads << "}}\n";
}

int main(int argc, char** argv) {
    try {
        const bool route = argc == 9 && std::string(argv[1]) == "route";
        const bool metrics = argc == 5 && std::string(argv[1]) == "metrics";
        if (!route && !metrics) throw std::runtime_error("illumina_input route|metrics 인자 오류");
        const int decode = metrics ? std::stoi(argv[4]) : 0;
        if (decode < 0) throw std::runtime_error("음수 decoder thread");
        std::unique_ptr<samFile, decltype(&hts_close)> in(sam_open(argv[2], "r"), hts_close);
        if (!in) throw std::runtime_error("Illumina 입력 열기 실패");
        const int eof = hts_check_EOF(in.get());
        if (eof == 0 || eof == -1) throw std::runtime_error("Illumina 입력 EOF 검사 실패");
        if (std::strcmp(argv[3], "-") && hts_set_fai_filename(in.get(), argv[3]) < 0)
            throw std::runtime_error("Illumina reference 설정 실패");
        if (decode && hts_set_threads(in.get(), decode) < 0)
            throw std::runtime_error("Illumina decoder 설정 실패");
        std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> header(sam_hdr_read(in.get()), sam_hdr_destroy);
        Bam read(bam_init1(), bam_destroy1);
        if (!header || !read) throw std::runtime_error("Illumina 헤더/레코드 초기화 실패");
        int status;
        if (route) {
            const bool unmapped = std::string(argv[4]) == "*";
            const bool include = std::stoi(argv[6]) != 0, collect = std::stoi(argv[7]) != 0;
            const bool preserve = std::string(argv[8]) == "preserve_source";
            std::unique_ptr<hts_idx_t, decltype(&hts_idx_destroy)> index(sam_index_load(in.get(), argv[2]), hts_idx_destroy);
            if (!index) throw std::runtime_error("Illumina routing index 열기 실패");
            std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_querys(index.get(), header.get(), argv[4]), hts_itr_destroy);
            if (!iter) throw std::runtime_error("Illumina routing region 조회 실패");
            // 다음 collate에서 제거하는 private BAM만 빠른 압축을 사용함.
            std::unique_ptr<samFile, decltype(&hts_close)> out(sam_open(argv[5], "wb1"), hts_close);
            if (!out || sam_hdr_write(out.get(), header.get()) < 0) throw std::runtime_error("routing BAM 헤더 기록 실패");
            std::array<int64_t, 11> counts{};
            while ((status = sam_itr_next(in.get(), iter.get(), read.get())) >= 0) {
                if (read->l_data > 64 * 1024 * 1024) throw std::runtime_error("입력 record buffer 상한 초과");
                const auto flag = read->core.flag;
                if (flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
                if (unmapped) {
                    if (!(flag & BAM_FUNMAP)) continue;
                    counts[10] += collect;
                    if (!include) continue;
                    replace_one(read.get(), "XU");
                    ++counts[1];
                } else {
                    if (flag & BAM_FUNMAP) continue;
                    const int group = hp(read.get());
                    if (collect) { ++counts[9]; ++counts[group == 1 ? 6 : group == 2 ? 7 : 8]; }
                    ++counts[0]; ++counts[group == 1 ? 2 : group == 2 ? 3 : 4];
                }
                if (flag & BAM_FDUP) {
                    ++counts[5];
                    if (preserve) replace_one(read.get(), "OD");
                }
                if (sam_write1(out.get(), header.get(), read.get()) < 0) throw std::runtime_error("routing BAM 기록 실패");
            }
            if (status < -1) throw std::runtime_error("Illumina routing 본문 해독 실패");
            if (hts_close(out.release()) != 0) throw std::runtime_error("routing BAM 닫기 실패");
            if (hts_close(in.release()) != 0) throw std::runtime_error("routing 입력 닫기 실패");
            result(counts, 1);
        } else {
            std::array<int64_t, 10> counts{};
            Bam first1(nullptr, bam_destroy1), first2(nullptr, bam_destroy1);
            int64_t n1 = 0, n2 = 0, other = 0;
            std::string name;
            const auto finish = [&] {
                if (first1 && first2) {
                    ++counts[0]; counts[1] += 2;
                    for (auto* selected : {first1.get(), first2.get()}) {
                        if (one(selected, "XU")) ++counts[3];
                        else { ++counts[2]; const int group = hp(selected); ++counts[group == 1 ? 4 : group == 2 ? 5 : 6]; }
                        counts[7] += one(selected, "OD");
                    }
                    counts[8] += n1 + n2 - 2;
                } else counts[8] += n1 + n2;
                counts[9] += other;
            };
            while ((status = sam_read1(in.get(), header.get(), read.get())) >= 0) {
                if (read->l_data > 64 * 1024 * 1024) throw std::runtime_error("입력 record buffer 상한 초과");
                const auto flag = read->core.flag;
                if (flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
                const std::string current(bam_get_qname(read.get()));
                if (current.empty() || current == "*") throw std::runtime_error("입력 통계 QNAME가 없음");
                if (!name.empty() && current != name) {
                    finish(); first1.reset(); first2.reset(); n1 = n2 = other = 0;
                }
                name = current;
                const auto mate = flag & (BAM_FREAD1 | BAM_FREAD2);
                if (mate == BAM_FREAD1) {
                    ++n1;
                    if (!first1) { first1.reset(bam_dup1(read.get())); if (!first1) throw std::bad_alloc(); }
                } else if (mate == BAM_FREAD2) {
                    ++n2;
                    if (!first2) { first2.reset(bam_dup1(read.get())); if (!first2) throw std::bad_alloc(); }
                } else ++other;
            }
            if (status < -1) throw std::runtime_error("Illumina 통계 본문 해독 실패");
            if (!name.empty()) finish();
            if (hts_close(in.release()) != 0) throw std::runtime_error("Illumina 통계 입력 닫기 실패");
            result(counts, 1 + decode + (decode > 0));
        }
        return 0;
    } catch (const CompatibleTagRequired& error) {
        std::cerr << error.what() << '\n'; return 75;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n'; return 1;
    }
}
