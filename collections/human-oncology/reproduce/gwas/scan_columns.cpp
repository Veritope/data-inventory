// C++17. Audit plain TSV data on stdin without emitting individual variants.
// Arguments are the expected width and zero-based indices of chromosome, start,
// end (same as start for point data), statistic, and a flag for -log10(p).
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <vector>
#include <limits>
using namespace std;
using i64 = int64_t;

template <typename T> bool parse(string_view s, T &v) {
    if (s.empty()) return false;
    const auto result = from_chars(s.data(), s.data()+s.size(), v);
    return result.ec == errc() && result.ptr == s.data()+s.size();
}

struct Chromosome {
    i64 rows=0, low=numeric_limits<i64>::max(), high=0, prior=-1, decreases=0, blocks=0;
    string last;
};

int main(int argc, char **argv) {
    if (argc!=7) return 2;
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int width=stoi(argv[1]), c=stoi(argv[2]), a=stoi(argv[3]), b=stoi(argv[4]);
    int p=stoi(argv[5]), islog=stoi(argv[6]);
    if (min({c,a,b,p})<0 || max({c,a,b,p})>=width || width>1000) return 2;
    string line,previous;
    getline(cin,line);
    if (count(line.begin(),line.end(),'\t')+1!=width) return 3;
    i64 n=0, wrong=0, no_coord=0, reversed=0, nonpositive=0, zero_stat=0, missing=0, invalid=0;
    map<string,Chromosome> groups;
    vector<string_view> row(width);
    while (getline(cin,line)) {
        n++;
        if (!line.empty() && line.back()=='\r') line.pop_back();
        string_view s(line);
        int index=0;
        while (index<width) {
            auto pos=s.find('\t');
            auto part=s.substr(0,pos);
            if (part.size()>=2 && part.front()=='"' && part.back()=='"') {
                part.remove_prefix(1); part.remove_suffix(1);
            }
            row[index++]=part;
            if (pos==string_view::npos) break;
            if (index==width) {index++;break;}
            s.remove_prefix(pos+1);
        }
        if (index!=width) { wrong++;continue; }
        double statistic=0;
        if (row[p].empty() || row[p]=="NA" || row[p]=="." || row[p]=="NaN" || row[p]=="nan") missing++;
        else if (!parse(row[p],statistic) || !isfinite(statistic) || statistic<0 || (!islog && statistic>1)) invalid++;
        else if (statistic==0) zero_stat++;
        i64 start,end;
        if (row[c].empty() || row[c]=="NA" || row[c]=="." || row[c].size()>60 ||
            !parse(row[a],start) || !parse(row[b],end)) { no_coord++; continue; }
        if (start>end) { reversed++;continue; }
        if (start<=0) nonpositive++;
        string chrom(row[c]);
        auto &g=groups[chrom];
        if (groups.size()>500) return 6;
        g.rows++;
        if (start<g.prior) g.decreases++;
        g.prior=start;
        if (chrom!=previous) g.blocks++;
        previous=chrom;
        g.low=min(g.low,start);g.high=max(g.high,end);
    }
    cout<<n<<'\t'<<wrong<<'\t'<<no_coord<<'\t'<<reversed<<'\t'<<nonpositive<<'\t'<<zero_stat
        <<'\t'<<missing<<'\t'<<invalid<<'\n';
    for (const auto &[chrom,g]:groups)
        cout<<chrom<<'\t'<<g.rows<<'\t'<<g.low<<'\t'<<g.high<<'\t'<<g.decreases<<'\t'<<g.blocks<<'\n';
    return !cin.eof();
}
