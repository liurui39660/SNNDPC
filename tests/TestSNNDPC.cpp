#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <list>
#include <numeric>
#include <queue>
#include <tuple>
#include <vector>

#include "../SNNDPC.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const char* msg) {
	if (!cond) {
		fprintf(stderr, "FAIL: %s\n", msg);
		g_failures++;
	}
}

std::vector<float> make_synthetic(int n, int d, int centers, uint64_t seed) {
	std::vector<float> data(static_cast<size_t>(n) * d);
	uint64_t s = seed;
	auto next_u32 = [&]() -> uint32_t {
		s ^= s << 13;
		s ^= s >> 7;
		s ^= s << 17;
		return static_cast<uint32_t>(s >> 32);
	};
	std::vector<float> c(static_cast<size_t>(centers) * d);
	for (auto& v : c) v = static_cast<float>(next_u32()) / 4294967296.0f;
	for (int i = 0; i < n; i++) {
		int cl = i % centers;
		for (int j = 0; j < d; j++) {
			float noise = (static_cast<float>(next_u32()) / 4294967296.0f - 0.5f) * 0.12f;
			data[static_cast<size_t>(i) * d + j] = c[static_cast<size_t>(cl) * d + j] + noise;
		}
	}
	return data;
}

std::vector<float> load_normalized_tsv(const char* path, int n, int d) {
	std::vector<float> data(static_cast<size_t>(n) * d);
	FILE* f = fopen(path, "r");
	if (!f) {
		fprintf(stderr, "FAIL: cannot open %s\n", path);
		std::exit(1);
	}
	int label = 0;
	for (int i = 0; i < n; i++) {
		if (fscanf(f, "%f %f %d\n", &data[i * d], &data[i * d + 1], &label) != 3) {
			fprintf(stderr, "FAIL: parse error in %s row %d\n", path, i);
			std::exit(1);
		}
	}
	fclose(f);
	std::vector<float> least(d, std::numeric_limits<float>::infinity());
	std::vector<float> most(d, -std::numeric_limits<float>::infinity());
	for (int i = 0; i < n; i++)
		for (int j = 0; j < d; j++) {
			least[j] = std::min(least[j], data[i * d + j]);
			most[j] = std::max(most[j], data[i * d + j]);
		}
	for (int i = 0; i < n; i++)
		for (int j = 0; j < d; j++)
			data[i * d + j] = (data[i * d + j] - least[j]) / (most[j] - least[j]);
	return data;
}

// Reference dense SNNDPC matching the original algorithm for small/medium verification inputs.
std::pair<std::vector<int>, std::vector<int>> reference_snndpc(int k, int n, int d, int nc, const float* data) {
	const int unassigned = -1;
	const float infinity = std::numeric_limits<float>::infinity();

	std::vector<float> distance(static_cast<size_t>(n) * n, 0.0f);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < i; j++) {
			for (int u = 0; u < d; u++)
				distance[static_cast<size_t>(i) * n + j] = static_cast<float>(
				    static_cast<double>(distance[static_cast<size_t>(i) * n + j]) +
				    pow(data[static_cast<size_t>(i) * d + u] - data[static_cast<size_t>(j) * d + u], 2));
			distance[static_cast<size_t>(i) * n + j] = std::sqrt(distance[static_cast<size_t>(i) * n + j]);
			distance[static_cast<size_t>(j) * n + i] = distance[static_cast<size_t>(i) * n + j];
		}

	std::vector<int> indexDistanceAsc(static_cast<size_t>(n) * n);
	std::vector<int> indexNeighbor(static_cast<size_t>(n) * k);
	for (int i = 0; i < n; i++) {
		auto row = indexDistanceAsc.begin() + static_cast<ptrdiff_t>(i) * n;
		std::iota(row, row + n, 0);
		std::sort(row, row + n, [&](int a, int b) {
			float da = distance[static_cast<size_t>(i) * n + a];
			float db = distance[static_cast<size_t>(i) * n + b];
			return da < db || (da == db && a < b);
		});
		std::copy(row, row + k, indexNeighbor.begin() + static_cast<ptrdiff_t>(i) * k);
		std::sort(indexNeighbor.begin() + static_cast<ptrdiff_t>(i) * k,
		          indexNeighbor.begin() + static_cast<ptrdiff_t>(i + 1) * k);
	}

	std::vector<int> indexSharedNeighbor(static_cast<size_t>(n) * n * k);
	std::vector<int> numSharedNeighbor(static_cast<size_t>(n) * n, 0);
	for (int i = 0; i < n; i++) {
		numSharedNeighbor[static_cast<size_t>(i) * n + i] = 0;
		for (int j = 0; j < i; j++) {
			int* out = indexSharedNeighbor.data() + static_cast<size_t>(i) * n * k + static_cast<size_t>(j) * k;
			int cnt = static_cast<int>(std::set_intersection(
				indexNeighbor.data() + static_cast<size_t>(i) * k,
				indexNeighbor.data() + static_cast<size_t>(i + 1) * k,
				indexNeighbor.data() + static_cast<size_t>(j) * k,
				indexNeighbor.data() + static_cast<size_t>(j + 1) * k,
				out
			) - out);
			numSharedNeighbor[static_cast<size_t>(j) * n + i] = numSharedNeighbor[static_cast<size_t>(i) * n + j] = cnt;
			std::copy(out, out + cnt, indexSharedNeighbor.data() + static_cast<size_t>(j) * n * k + static_cast<size_t>(i) * k);
		}
	}

	std::vector<float> similarity(static_cast<size_t>(n) * n, 0.0f);
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) {
			const int cnt = numSharedNeighbor[static_cast<size_t>(i) * n + j];
			const int* first = indexSharedNeighbor.data() + static_cast<size_t>(i) * n * k + static_cast<size_t>(j) * k;
			const int* last = first + cnt;
			if (std::binary_search(first, last, i) && std::binary_search(first, last, j)) {
				float sum = 0.0f;
				for (int u = 0; u < cnt; u++) {
					int s = first[u];
					sum += distance[static_cast<size_t>(i) * n + s] + distance[static_cast<size_t>(j) * n + s];
				}
				similarity[static_cast<size_t>(j) * n + i] = similarity[static_cast<size_t>(i) * n + j] =
				    static_cast<float>(pow(cnt, 2) / sum);
			}
		}
	}

	std::vector<float> rho(n);
	std::vector<float> simDesc(n);
	for (int i = 0; i < n; i++) {
		std::copy(similarity.begin() + static_cast<ptrdiff_t>(i) * n,
		          similarity.begin() + static_cast<ptrdiff_t>(i + 1) * n, simDesc.begin());
		std::sort(simDesc.begin(), simDesc.end(), std::greater<>());
		rho[i] = static_cast<float>(std::accumulate(simDesc.begin(), simDesc.begin() + k, 0));
	}

	std::vector<float> delta(n, infinity);
	std::vector<float> distSum(n, 0.0f);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < k; j++)
			distSum[i] += distance[static_cast<size_t>(i) * n + indexNeighbor[static_cast<size_t>(i) * k + j]];
	std::vector<int> idxRho(n);
	std::iota(idxRho.begin(), idxRho.end(), 0);
	std::sort(idxRho.begin(), idxRho.end(), [&](int a, int b) { return rho[a] > rho[b]; });
	for (int i = 1; i < n; i++) {
		int a = idxRho[i];
		for (int j = 0; j < i; j++) {
			int b = idxRho[j];
			delta[a] = std::min(delta[a], distance[static_cast<size_t>(a) * n + b] * (distSum[a] + distSum[b]));
		}
	}
	delta[idxRho[0]] = -infinity;
	delta[idxRho[0]] = *std::max_element(delta.begin(), delta.end());

	std::vector<float> gamma(n);
	for (int i = 0; i < n; i++) gamma[i] = rho[i] * delta[i];

	std::vector<int> assignment(n, unassigned);
	std::vector<int> centroid(nc);
	std::vector<int> idxGamma(n);
	std::iota(idxGamma.begin(), idxGamma.end(), 0);
	std::sort(idxGamma.begin(), idxGamma.end(), [&](int a, int b) { return gamma[a] > gamma[b]; });
	std::copy(idxGamma.begin(), idxGamma.begin() + nc, centroid.begin());
	std::sort(centroid.begin(), centroid.end());
	for (int i = 0; i < nc; i++) assignment[centroid[i]] = i;

	std::queue<int> q;
	for (int i = 0; i < nc; i++) q.push(centroid[i]);
	while (!q.empty()) {
		int a = q.front();
		q.pop();
		for (int i = 0; i < k; i++) {
			int b = indexNeighbor[static_cast<size_t>(a) * k + i];
			if (assignment[b] == unassigned && numSharedNeighbor[static_cast<size_t>(a) * n + b] * 2 >= k) {
				assignment[b] = assignment[a];
				q.push(b);
			}
		}
	}

	std::list<int> idxUn;
	for (int i = 0; i < n; i++)
		if (assignment[i] == unassigned) idxUn.push_back(i);
	int numUn = static_cast<int>(idxUn.size());
	std::vector<int> numNb(static_cast<size_t>(numUn) * nc);
	while (numUn) {
		std::fill(numNb.begin(), numNb.begin() + static_cast<ptrdiff_t>(numUn) * nc, 0);
		int i = 0;
		for (int a : idxUn) {
			for (int j = 0; j < k; j++) {
				int b = indexDistanceAsc[static_cast<size_t>(a) * n + j];
				if (assignment[b] != unassigned)
					++numNb[static_cast<size_t>(i) * nc + assignment[b]];
			}
			i++;
		}
		if (int most = *std::max_element(numNb.begin(), numNb.begin() + static_cast<ptrdiff_t>(numUn) * nc)) {
			auto it = idxUn.begin();
			for (int j = 0; j < numUn; j++) {
				auto first = numNb.begin() + static_cast<ptrdiff_t>(j) * nc;
				auto last = first + nc;
				auto cur = std::find(first, last, most);
				if (cur == last) ++it;
				else {
					assignment[*it] = static_cast<int>(cur - first);
					it = idxUn.erase(it);
				}
			}
			numUn = static_cast<int>(idxUn.size());
		} else k++;
	}
	return {centroid, assignment};
}

void test_distance_kernel() {
	// Exercise block boundary (128), tile boundary (32), odd/small/large d, n=1, d=0
	for (auto [n, d] : std::vector<std::pair<int, int>>{
	         {1, 2}, {2, 1}, {17, 3}, {35, 2}, {135, 64}, {65, 7}}) {
		auto data = make_synthetic(n, d, 4, 0x9e3779b97f4a7c15ULL ^ (n * 31 + d));
		std::vector<float> got(static_cast<size_t>(n) * n, -1.0f);
		snndpc_detail::compute_pairwise_distances(n, d, data.data(), got.data());

		std::vector<float> ref(static_cast<size_t>(n) * n, 0.0f);
		for (int i = 0; i < n; i++)
			for (int j = 0; j < i; j++) {
				for (int u = 0; u < d; u++)
					ref[static_cast<size_t>(i) * n + j] = static_cast<float>(
					    static_cast<double>(ref[static_cast<size_t>(i) * n + j]) +
					    pow(data[static_cast<size_t>(i) * d + u] - data[static_cast<size_t>(j) * d + u], 2));
				ref[static_cast<size_t>(i) * n + j] = std::sqrt(ref[static_cast<size_t>(i) * n + j]);
				ref[static_cast<size_t>(j) * n + i] = ref[static_cast<size_t>(i) * n + j];
			}

		size_t bad = 0;
		for (size_t idx = 0; idx < ref.size(); idx++) {
			uint32_t a, b;
			std::memcpy(&a, &got[idx], 4);
			std::memcpy(&b, &ref[idx], 4);
			if (a != b) bad++;
		}
		check(bad == 0, "compute_pairwise_distances matches exact reference (0 ULP)");
	}

	// d=0 edge case
	std::vector<float> d0(9, -1.0f);
	float dummy = 0.0f;
	snndpc_detail::compute_pairwise_distances(3, 0, &dummy, d0.data());
	for (float v : d0) check(v == 0.0f, "compute_pairwise_distances d=0 zeroes matrix");
}

void test_top_k_selection() {
	// Exercise bounded heap (k <= 64 and k > 64), nth_element fallback (k*4 >= n), k == n, and ties
	struct Case { int n; int k; };
	for (auto c : std::vector<Case>{{20, 4}, {300, 35}, {300, 70}, {40, 15}, {12, 12}, {100, 1}}) {
		auto data = make_synthetic(c.n, 1, 3, 0x12345ULL + c.n * 17 + c.k);
		// Inject exact ties near the front and back
		if (c.n >= 20) {
			data[3] = data[11] = data[c.n - 2] = 0.25f;
		}
		std::vector<int> got(c.k, -1);
		snndpc_detail::select_top_k_neighbors(data.data(), c.n, c.k, got.data());

		std::vector<int> idx(c.n);
		std::iota(idx.begin(), idx.end(), 0);
		std::sort(idx.begin(), idx.end(), [&](int a, int b) {
			return data[a] < data[b] || (data[a] == data[b] && a < b);
		});
		std::vector<int> expected(idx.begin(), idx.begin() + c.k);
		std::sort(expected.begin(), expected.end());

		check(got == expected, "select_top_k_neighbors matches deterministic reference across all paths");
	}
}

void test_end_to_end_synthetic() {
	// Case 1: normal k <= 64 with Step 1 & Step 2 active
	{
		auto data = make_synthetic(180, 5, 4, 0xfeedfaceULL);
		auto [rc, ra] = reference_snndpc(10, 180, 5, 4, data.data());
		auto [gc, ga] = SNNDPC(10, 180, 5, 4, data.data());
		check(std::equal(rc.begin(), rc.end(), gc), "synthetic n=180 k=10 centroids match reference");
		check(std::equal(ra.begin(), ra.end(), ga), "synthetic n=180 k=10 assignments match reference");
		delete[] gc;
		delete[] ga;
	}
	// Case 2: k > 64 exercises dynamic heap fallback in both select_top_k_neighbors and SNN loop
	{
		auto data = make_synthetic(140, 3, 2, 0xcafebabeULL);
		auto [rc, ra] = reference_snndpc(70, 140, 3, 2, data.data());
		auto [gc, ga] = SNNDPC(70, 140, 3, 2, data.data());
		check(std::equal(rc.begin(), rc.end(), gc), "synthetic n=140 k=70 (>64 stack cap) centroids match reference");
		check(std::equal(ra.begin(), ra.end(), ga), "synthetic n=140 k=70 (>64 stack cap) assignments match reference");
		delete[] gc;
		delete[] ga;
	}
	// Case 3: small k=3 with isolated cluster triggering Step 2 k++ increment
	{
		auto data = make_synthetic(90, 2, 3, 0xdeadbeefULL);
		// Push two points far away so Step 1 leaves them unassigned and Step 2 must expand k
		data[0] = 10.0f; data[1] = 10.0f;
		data[2] = 10.001f; data[3] = 10.001f;
		auto [rc, ra] = reference_snndpc(3, 90, 2, 3, data.data());
		auto [gc, ga] = SNNDPC(3, 90, 2, 3, data.data());
		check(std::equal(rc.begin(), rc.end(), gc), "synthetic outlier k++ fallback centroids match reference");
		check(std::equal(ra.begin(), ra.end(), ga), "synthetic outlier k++ fallback assignments match reference");
		delete[] gc;
		delete[] ga;
	}
	// Case 4: high-dimensional d=64
	{
		auto data = make_synthetic(120, 64, 4, 0x55aa55aaULL);
		auto [rc, ra] = reference_snndpc(12, 120, 64, 4, data.data());
		auto [gc, ga] = SNNDPC(12, 120, 64, 4, data.data());
		check(std::equal(rc.begin(), rc.end(), gc), "synthetic d=64 centroids match reference");
		check(std::equal(ra.begin(), ra.end(), ga), "synthetic d=64 assignments match reference");
		delete[] gc;
		delete[] ga;
	}
	// Case 5: >k identical duplicate points (verifies mutual-kNN duplicate handling)
	{
		auto data = make_synthetic(60, 2, 2, 0x7777ULL);
		for (int i = 0; i < 10; i++) {
			data[i * 2 + 0] = 0.0f;
			data[i * 2 + 1] = 0.0f;
		}
		auto [rc, ra] = reference_snndpc(4, 60, 2, 2, data.data());
		auto [gc, ga] = SNNDPC(4, 60, 2, 2, data.data());
		check(std::equal(rc.begin(), rc.end(), gc), "duplicate points mutual-kNN edge case centroids match");
		check(std::equal(ra.begin(), ra.end(), ga), "duplicate points mutual-kNN edge case assignments match");
		delete[] gc;
		delete[] ga;
	}
	// Case 6: multi-scale density clusters (sensitive to delta's distanceNeighborSum[a] + distanceNeighborSum[b])
	{
		std::vector<float> data;
		auto add_pt = [&](float x, float y) { data.push_back(x); data.push_back(y); };
		uint64_t s = 0x3141592653589793ULL;
		auto rng_f = [&]() {
			s ^= s << 13; s ^= s >> 7; s ^= s << 17;
			return static_cast<float>(static_cast<uint32_t>(s >> 32)) / 4294967296.0f - 0.5f;
		};
		// Very tight cluster at (0, 0)
		for (int i = 0; i < 25; i++) add_pt(rng_f() * 0.02f, rng_f() * 0.02f);
		// Medium cluster at (0.35, 0)
		for (int i = 0; i < 25; i++) add_pt(0.35f + rng_f() * 0.25f, rng_f() * 0.25f);
		// Very diffuse cluster at (1.5, 0)
		for (int i = 0; i < 25; i++) add_pt(1.5f + rng_f() * 1.2f, rng_f() * 1.2f);
		// Second tight cluster near diffuse cluster at (2.1, 0)
		for (int i = 0; i < 25; i++) add_pt(2.1f + rng_f() * 0.03f, rng_f() * 0.03f);
		int n = static_cast<int>(data.size() / 2);
		auto [rc, ra] = reference_snndpc(8, n, 2, 4, data.data());
		auto [gc, ga] = SNNDPC(8, n, 2, 4, data.data());
		check(std::equal(rc.begin(), rc.end(), gc), "multi-scale density delta centroids match reference");
		check(std::equal(ra.begin(), ra.end(), ga), "multi-scale density delta assignments match reference");
		delete[] gc;
		delete[] ga;
	}
}

void test_shipped_datasets() {
	struct DS { const char* name; const char* path; int k, n, d, nc; };
	const DS datasets[] = {
		{"Flame", SOLUTION_DIR "data/Flame.tsv", 5, 240, 2, 2},
		{"Pathbased", SOLUTION_DIR "data/Pathbased.tsv", 12, 300, 2, 3},
		{"Spiral", SOLUTION_DIR "data/Spiral.tsv", 5, 312, 2, 3},
		{"R15", SOLUTION_DIR "data/R15.tsv", 15, 600, 2, 15},
		{"Aggregation", SOLUTION_DIR "data/Aggregation.tsv", 15, 788, 2, 7},
	};
	for (const auto& ds : datasets) {
		auto data = load_normalized_tsv(ds.path, ds.n, ds.d);
		auto [rc, ra] = reference_snndpc(ds.k, ds.n, ds.d, ds.nc, data.data());
		auto [gc, ga] = SNNDPC(ds.k, ds.n, ds.d, ds.nc, data.data());
		bool ok = std::equal(rc.begin(), rc.end(), gc) && std::equal(ra.begin(), ra.end(), ga);
		check(ok, ds.name);
		delete[] gc;
		delete[] ga;
	}
}

} // namespace

int main() {
	test_distance_kernel();
	test_top_k_selection();
	test_end_to_end_synthetic();
	test_shipped_datasets();
	if (g_failures == 0) {
		printf("All TestSNNDPC checks passed.\n");
		return 0;
	}
	fprintf(stderr, "%d TestSNNDPC check(s) failed.\n", g_failures);
	return 1;
}
