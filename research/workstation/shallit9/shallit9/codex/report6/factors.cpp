#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

static void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Rank doubling with stable counting sorts on the second and first ranks.
static std::vector<int> suffix_array(const std::vector<int>& text) {
    const int length = int(text.size());
    std::vector<int> order(length), sorted(length), rank = text, next(length), counts(length + 5);
    std::iota(order.begin(), order.end(), 0);
    int classes = 4;
    for (int step = 1; step < length; step *= 2) {
        const auto sort_by = [&](int shift) {
            auto key = [&](int i) { return i + shift < length ? rank[i + shift] : 0; };
            std::fill_n(counts.begin(), classes + 1, 0);
            for (int i : order) ++counts[key(i)];
            for (int i = 1; i <= classes; ++i) counts[i] += counts[i - 1];
            for (auto i = order.rbegin(); i != order.rend(); ++i) sorted[--counts[key(*i)]] = *i;
            order.swap(sorted);
        };
        sort_by(step);
        sort_by(0);
        int new_classes = 0;
        auto second = [&](int i) { return i + step < length ? rank[i + step] : 0; };
        for (int i = 0; i < length; ++i) {
            const int k = order[i];
            if (!i || rank[k] != rank[order[i - 1]] || second(k) != second(order[i - 1])) ++new_classes;
            next[k] = new_classes;
        }
        rank.swap(next);
        classes = new_classes;
        if (classes == length) break;
    }
    return order;
}

static std::vector<int> adjacent_lcp(const std::vector<int>& text, const std::vector<int>& suffixes) {
    const int length = int(text.size());
    std::vector<int> rank(length), lcp(length);
    for (int j = 0; j < length; ++j) rank[suffixes[j]] = j;
    for (int i = 0, common = 0; i < length; ++i) {
        const int j = rank[i];
        if (j == 0) { common = 0; continue; }
        const int previous = suffixes[j - 1];
        while (i + common < length && previous + common < length &&
               text[i + common] == text[previous + common]) ++common;
        lcp[j] = common;
        if (common) --common;
    }
    return lcp;
}

int main(int argc, char** argv) try {
    require(argc == 4, "usage: factors N contexts.tsv counts.tsv");
    const int n = std::stoi(argv[1]), max_length = 2 * n - 1;
    std::ifstream contexts(argv[2]);
    std::string line;
    require(n > 0 && n <= 131072 && bool(std::getline(contexts, line)) &&
            line == "pair\tanchor\tdepth\tblock", "bad context header or order");
    int anchor, depth, block, last = 0, total = 0, size = 0;
    std::string pair;
    std::array<int, 16> used{};
    std::vector<int> text((1 << 5) * max_length * 2, 1);
    // Independent generation by a[2i] and a[2i+1], starting at a[0]=1.
    constexpr int even[] = {0, 1, 2, 1, 3}, odd[] = {0, 2, 3, 4, 2};
    for (int i = 1; i < int(text.size()); ++i)
        text[i] = (i & 1 ? odd : even)[text[i >> 1]];
    std::vector<bool> selected(text.size());
    while (contexts >> pair >> anchor >> depth >> block) {
        require(pair.size() == 2 && depth >= 0 && depth <= 18 && block == (1 << depth)
                && max_length <= block && (block == 1 || block / 2 < max_length) && anchor >= 0 && anchor < 31,
                "invalid context");
        const int first = text[anchor], second = text[anchor + 1];
        require(pair[0] == '0' + first && pair[1] == '0' + second, "context anchor disagrees with automaton");
        require(!used[4 * (first - 1) + (second - 1)]++, "duplicate pair");
        for (int k = anchor * block; k < (anchor + 1) * block; ++k) selected[k] = true;
        last = std::max(last, (anchor + 1) * block);
        size = block;
        total += block;
    }
    for (int k = 0; k < 31; ++k)
        require(used[4 * (text[k] - 1) + (text[k + 1] - 1)] == 1, "missing seed pair");
    require(contexts.eof() && total == 9 * size, "incomplete context file");
    text.resize(last + max_length - 1);
    const auto suffixes = suffix_array(text);
    const auto lcp = adjacent_lcp(text, suffixes);
    std::vector<int> histogram(max_length + 1);
    int count = 0, common = max_length;
    for (int j = 0; j < int(text.size()); ++j) {
        common = std::min(common, lcp[j]);
        if (!selected[suffixes[j]]) continue;
        if (count++) ++histogram[common];
        common = max_length;
    }
    require(count == total, "lost a candidate suffix");
    std::ofstream out(argv[3]);
    out << "length\tfactors\n";
    int distinct = count;
    for (int length = max_length; length >= 1; --length) distinct -= histogram[length];
    require(distinct == 4, "expected four letters");
    const int initial = distinct;
    for (int length = 1; length <= max_length; ++length) {
        out << length << '\t' << distinct << '\n';
        if (length < max_length) distinct += histogram[length];
    }
    out.close();
    require(bool(out) && distinct == total - histogram[max_length], "count table failed");
    std::cout << "candidate_suffixes=" << count << " automaton_terms=" << text.size()
              << " factors_length_1=" << initial << " factors_length_" << max_length << '=' << distinct << '\n';
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
