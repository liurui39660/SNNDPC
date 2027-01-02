#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <queue>
#include <tuple>
#include <vector>

#ifdef ParallelProvider_IntelTBB
#include <tbb/parallel_for.h>
#elif defined(ParallelProvider_OpenMP) || defined(_OPENMP)
#include <omp.h>
#endif

namespace snndpc_detail {

// Transposed SoA blocked Euclidean distance kernel.
// Preserves exact u=0..d-1 sequential double-promoted squaring semantics
// (matching pow(diff, 2) in C++20) while auto-vectorizing across j and
// mirroring lower->upper entries in cache-blocked tiles.
inline void compute_pairwise_distances(int n, int d, const float* data, float* distance) {
	if (n <= 0) return;
	for (int i = 0; i < n; i++)
		distance[static_cast<size_t>(i) * n + i] = 0.0f;
	if (n == 1) return;
	if (d <= 0) {
		std::fill(distance, distance + static_cast<size_t>(n) * n, 0.0f);
		return;
	}

	std::vector<float> dataT(static_cast<size_t>(d) * static_cast<size_t>(n));
	for (int i = 0; i < n; i++) {
		const float* row = data + static_cast<size_t>(i) * d;
		for (int u = 0; u < d; u++)
			dataT[static_cast<size_t>(u) * n + i] = row[u];
	}

	const float* dataTPtr = dataT.data();
	constexpr int kBlock = 128;

#ifdef ParallelProvider_IntelTBB
	tbb::parallel_for(1, n, [&](int i) {
#else // @formatter:off
	#if defined(ParallelProvider_OpenMP) || defined(_OPENMP)
	#pragma omp parallel for schedule(dynamic, 16)
	#endif
	for (int i = 1; i < n; i++) {
#endif // @formatter:on
		float* distRow = distance + static_cast<size_t>(i) * n;
		float acc[kBlock];
		for (int j0 = 0; j0 < i; j0 += kBlock) {
			const int len = std::min(kBlock, i - j0);
			for (int b = 0; b < len; b++)
				acc[b] = 0.0f;
			for (int u = 0; u < d; u++) {
				const float xi = dataTPtr[static_cast<size_t>(u) * n + i];
				const float* col = dataTPtr + static_cast<size_t>(u) * n + j0;
				for (int b = 0; b < len; b++) {
					const double diff = static_cast<double>(xi - col[b]);
					acc[b] = static_cast<float>(static_cast<double>(acc[b]) + diff * diff);
				}
			}
			for (int b = 0; b < len; b++)
				distRow[j0 + b] = std::sqrt(acc[b]);
		}
#ifdef ParallelProvider_IntelTBB
	});
#else // @formatter:off
	}
#endif // @formatter:on

	constexpr int kTile = 32;
	const int nTiles = (n + kTile - 1) / kTile;
#ifdef ParallelProvider_IntelTBB
	tbb::parallel_for(0, nTiles, [&](int ti) {
#else // @formatter:off
	#if defined(ParallelProvider_OpenMP) || defined(_OPENMP)
	#pragma omp parallel for schedule(dynamic, 4)
	#endif
	for (int ti = 0; ti < nTiles; ti++) {
#endif // @formatter:on
		const int i0 = ti * kTile;
		const int iEnd = std::min(i0 + kTile, n);
		for (int j0 = 0; j0 <= i0; j0 += kTile) {
			const int jEnd = std::min(j0 + kTile, n);
			for (int i = i0; i < iEnd; i++) {
				const float* srcRow = distance + static_cast<size_t>(i) * n;
				const int jLimit = std::min(jEnd, i);
				for (int j = j0; j < jLimit; j++)
					distance[static_cast<size_t>(j) * n + i] = srcRow[j];
			}
		}
#ifdef ParallelProvider_IntelTBB
	});
#else // @formatter:off
	}
#endif // @formatter:on
}

struct DistIdx {
	float dist;
	int idx;
};

inline bool dist_idx_less(const DistIdx& a, const DistIdx& b) {
	return a.dist < b.dist || (a.dist == b.dist && a.idx < b.idx);
}

inline void select_top_k_neighbors(const float* distRow, int n, int k, int* outSortedIdx) {
	if (k <= 0 || n <= 0) return;
	if (k >= n) {
		std::iota(outSortedIdx, outSortedIdx + n, 0);
		return;
	}
	if (k * 4 < n) {
		constexpr int kStackCap = 64;
		DistIdx smallHeap[kStackCap];
		std::vector<DistIdx> dynHeap;
		DistIdx* heap = smallHeap;
		if (k > kStackCap) {
			dynHeap.resize(static_cast<size_t>(k));
			heap = dynHeap.data();
		}
		for (int j = 0; j < k; j++)
			heap[j] = {distRow[j], j};
		std::make_heap(heap, heap + k, dist_idx_less);
		float topDist = heap[0].dist;
		int topIdx = heap[0].idx;
		for (int j = k; j < n; j++) {
			const float dj = distRow[j];
			if (dj <= topDist) {
				if (dj < topDist || j < topIdx) {
					int pos = 0;
					while (true) {
						const int left = 2 * pos + 1;
						if (left >= k) break;
						const int right = left + 1;
						const int largest = (right < k && dist_idx_less(heap[left], heap[right])) ? right : left;
						if (dj > heap[largest].dist || (dj == heap[largest].dist && j > heap[largest].idx)) break;
						heap[pos] = heap[largest];
						pos = largest;
					}
					heap[pos] = {dj, j};
					topDist = heap[0].dist;
					topIdx = heap[0].idx;
				}
			}
		}
		for (int j = 0; j < k; j++)
			outSortedIdx[j] = heap[j].idx;
	} else {
		std::vector<DistIdx> row(static_cast<size_t>(n));
		for (int j = 0; j < n; j++)
			row[j] = {distRow[j], j};
		std::nth_element(row.begin(), row.begin() + k, row.end(), dist_idx_less);
		for (int j = 0; j < k; j++)
			outSortedIdx[j] = row[j].idx;
	}
	std::sort(outSortedIdx, outSortedIdx + k); // For set_intersection()
}

} // namespace snndpc_detail

auto SNNDPC(int k, int n, int d, int nc, float* data) {
	const int unassigned = -1;
	const float infinity = std::numeric_limits<float>::infinity();

	// Compute distance
	// --------------------------------------------------------------------------------

	const auto distance = new float[static_cast<size_t>(n) * n];
	snndpc_detail::compute_pairwise_distances(n, d, data, distance);

	// Compute neighbor
	// --------------------------------------------------------------------------------

	const auto indexNeighbor = new int[static_cast<size_t>(n) * k];
#ifdef ParallelProvider_IntelTBB
	tbb::parallel_for(0, n, [&](int i) {
#else // @formatter:off
	#if defined(ParallelProvider_OpenMP) || defined(_OPENMP)
	#pragma omp parallel for
	#endif
	for (int i = 0; i < n; i++) {
#endif // @formatter:on
		snndpc_detail::select_top_k_neighbors(
			distance + static_cast<size_t>(i) * n, n, k,
			indexNeighbor + static_cast<size_t>(i) * k
		);
#ifdef ParallelProvider_IntelTBB
	});
#else // @formatter:off
	}
#endif // @formatter:on

	// Compute shared neighbor, similarity, and ρ
	// --------------------------------------------------------------------------------

	// Only directed k-NN pairs (a, b) with b in N(a) are queried in step 1,
	// and only mutual k-NN pairs (i in N(j) and j in N(i)) have non-zero similarity.
	const auto numSharedNeighbor = new int[static_cast<size_t>(n) * k];
	const auto rho = new float[n];
#ifdef ParallelProvider_IntelTBB
	tbb::parallel_for(0, n, [&](int i) {
#else // @formatter:off
	#if defined(ParallelProvider_OpenMP) || defined(_OPENMP)
	#pragma omp parallel for
	#endif
	for (int i = 0; i < n; i++) {
#endif // @formatter:on
		constexpr int kStackCap = 64;
		int smallShared[kStackCap];
		float smallSim[kStackCap];
		std::vector<int> dynShared;
		std::vector<float> dynSim;
		int* shared = smallShared;
		float* rowSim = smallSim;
		if (k > kStackCap) {
			dynShared.resize(static_cast<size_t>(k));
			dynSim.resize(static_cast<size_t>(k));
			shared = dynShared.data();
			rowSim = dynSim.data();
		}

		const int* nbI = indexNeighbor + static_cast<size_t>(i) * k;
		const float* distI = distance + static_cast<size_t>(i) * n;
		int* numRow = numSharedNeighbor + static_cast<size_t>(i) * k;
		int simCount = 0;

		for (int t = 0; t < k; t++) {
			const int j = nbI[t];
			if (j == i) {
				numRow[t] = 0;
				continue;
			}
			const int* nbJ = indexNeighbor + static_cast<size_t>(j) * k;
			const int cnt = static_cast<int>(
				std::set_intersection(nbI, nbI + k, nbJ, nbJ + k, shared) - shared
			);
			numRow[t] = cnt;
			if (std::binary_search(nbJ, nbJ + k, i)) {
				const float* distJ = distance + static_cast<size_t>(j) * n;
				float sum = 0.0f;
				for (int u = 0; u < cnt; u++) {
					const int s = shared[u];
					sum += distI[s] + distJ[s];
				}
				const double cntD = static_cast<double>(cnt);
				rowSim[simCount++] = static_cast<float>((cntD * cntD) / static_cast<double>(sum));
			}
		}
		std::sort(rowSim, rowSim + simCount, std::greater<>());
		std::fill(rowSim + simCount, rowSim + k, 0.0f);
		rho[i] = static_cast<float>(std::accumulate(rowSim, rowSim + k, 0));
#ifdef ParallelProvider_IntelTBB
	});
#else // @formatter:off
	}
#endif // @formatter:on

	// Compute δ
	// --------------------------------------------------------------------------------

	const auto delta = new float[n];
	const auto distanceNeighborSum = new float[n];
	const auto indexRhoDesc = new int[n];
	std::fill(delta, delta + n, infinity);
	std::fill(distanceNeighborSum, distanceNeighborSum + n, 0.0f);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < k; j++)
			distanceNeighborSum[i] += distance[static_cast<size_t>(i) * n + indexNeighbor[static_cast<size_t>(i) * k + j]];
	std::iota(indexRhoDesc, indexRhoDesc + n, 0);
	std::sort(indexRhoDesc, indexRhoDesc + n, [&](int a, int b) { return rho[a] > rho[b]; });
	std::vector<float> orderedSum(static_cast<size_t>(n));
	for (int i = 0; i < n; i++)
		orderedSum[i] = distanceNeighborSum[indexRhoDesc[i]];
#ifdef ParallelProvider_IntelTBB
	tbb::parallel_for(1, n, [&](int i) {
#else // @formatter:off
	#if defined(ParallelProvider_OpenMP) || defined(_OPENMP)
	#pragma omp parallel for schedule(dynamic, 16)
	#endif
	for (int i = 1; i < n; i++) {
#endif // @formatter:on
		const int a = indexRhoDesc[i];
		const float* distA = distance + static_cast<size_t>(a) * n;
		const float sumA = orderedSum[i];
		float best = infinity;
		for (int j = 0; j < i; j++) {
			const int b = indexRhoDesc[j];
			best = std::min(best, distA[b] * (sumA + orderedSum[j]));
		}
		delta[a] = best;
#ifdef ParallelProvider_IntelTBB
	});
#else // @formatter:off
	}
#endif // @formatter:on
	delta[indexRhoDesc[0]] = -infinity;
	delta[indexRhoDesc[0]] = *std::max_element(delta, delta + n);
	delete[] distanceNeighborSum;
	delete[] indexRhoDesc;

	// Compute γ
	// --------------------------------------------------------------------------------

	const auto gamma = new float[n];
	for (int i = 0; i < n; i++)
		gamma[i] = rho[i] * delta[i];
	delete[] rho;
	delete[] delta;

	// Compute centroid
	// --------------------------------------------------------------------------------

	const auto indexAssignment = new int[n];
	const auto indexCentroid = new int[nc];
	const auto indexGammaDesc = new int[n];
	std::fill(indexAssignment, indexAssignment + n, unassigned);
	std::iota(indexGammaDesc, indexGammaDesc + n, 0);
	std::sort(indexGammaDesc, indexGammaDesc + n, [&](int a, int b) { return gamma[a] > gamma[b]; });
	std::copy(indexGammaDesc, indexGammaDesc + nc, indexCentroid);
	std::sort(indexCentroid, indexCentroid + nc);
	for (int i = 0; i < nc; i++)
		indexAssignment[indexCentroid[i]] = i;
	delete[] gamma;
	delete[] indexGammaDesc;

	// Assign non centroid step 1
	// --------------------------------------------------------------------------------

	std::queue<int> queue;
	for (int i = 0; i < nc; i++)
		queue.push(indexCentroid[i]);
	while (!queue.empty()) {
		int a = queue.front();
		queue.pop();
		for (int i = 0; i < k; i++) {
			int b = indexNeighbor[static_cast<size_t>(a) * k + i];
			if (indexAssignment[b] == unassigned && numSharedNeighbor[static_cast<size_t>(a) * k + i] * 2 >= k) {
				indexAssignment[b] = indexAssignment[a];
				queue.push(b);
			}
		}
	}
	delete[] indexNeighbor;
	delete[] numSharedNeighbor;

	// Assign non centroid step 2
	// --------------------------------------------------------------------------------

	std::vector<int> unassignedRows;
	for (int i = 0; i < n; i++)
		if (indexAssignment[i] == unassigned)
			unassignedRows.push_back(i);

	int numUnassigned = static_cast<int>(unassignedRows.size());
	std::vector<int> rowOrder;
	if (numUnassigned > 0) {
		rowOrder.resize(static_cast<size_t>(numUnassigned) * n);
#ifdef ParallelProvider_IntelTBB
		tbb::parallel_for(0, numUnassigned, [&](int r) {
#else // @formatter:off
		#if defined(ParallelProvider_OpenMP) || defined(_OPENMP)
		#pragma omp parallel for
		#endif
		for (int r = 0; r < numUnassigned; r++) {
#endif // @formatter:on
			const int a = unassignedRows[r];
			const float* distRow = distance + static_cast<size_t>(a) * n;
			int* outRow = rowOrder.data() + static_cast<size_t>(r) * n;
			std::iota(outRow, outRow + n, 0);
			std::sort(outRow, outRow + n, [&](int x, int y) { return distRow[x] < distRow[y]; });
#ifdef ParallelProvider_IntelTBB
		});
#else // @formatter:off
		}
#endif // @formatter:on
	}
	delete[] distance;

	std::vector<int> unassignedSlot(static_cast<size_t>(numUnassigned));
	std::iota(unassignedSlot.begin(), unassignedSlot.end(), 0);
	const auto numNeighborAssignment = new int[static_cast<size_t>(numUnassigned) * nc];
	while (numUnassigned) {
		std::fill(numNeighborAssignment, numNeighborAssignment + static_cast<size_t>(numUnassigned) * nc, 0);
		for (int i = 0; i < numUnassigned; i++) {
			const int* ordRow = rowOrder.data() + static_cast<size_t>(unassignedSlot[i]) * n;
			for (int j = 0; j < k; j++) {
				int b = ordRow[j];
				if (indexAssignment[b] != unassigned)
					++numNeighborAssignment[static_cast<size_t>(i) * nc + indexAssignment[b]];
			}
		}
		if (int most = *std::max_element(numNeighborAssignment, numNeighborAssignment + static_cast<size_t>(numUnassigned) * nc)) {
			int nextCount = 0;
			for (int j = 0; j < numUnassigned; j++) {
				const auto first = numNeighborAssignment + static_cast<size_t>(j) * nc;
				const auto last = first + nc;
				const auto current = std::find(first, last, most); // In MATLAB, if multiple hits, the last will be used
				if (current == last) {
					unassignedSlot[nextCount++] = unassignedSlot[j];
				} else {
					indexAssignment[unassignedRows[unassignedSlot[j]]] = static_cast<int>(current - first);
				}
			}
			numUnassigned = nextCount;
		} else k++;
	}
	delete[] numNeighborAssignment;

	// Return
	// --------------------------------------------------------------------------------

	return std::tuple{indexCentroid, indexAssignment};
}
