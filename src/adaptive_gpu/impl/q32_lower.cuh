#pragma once

/** Production lower query: two warps of 32 threads, shared stack of 64.
 *
 * Slot identity is `ix*16 + iy*4 + iz`. Each warp owns a 32-point group of the
 * 4x4x4 package. Point-box tests use a finite safe upper of the running best
 * and the package U² bound, so a farther box is never kept. Internal nodes
 * expand only when any lane votes keep. Stack overflow sets `lower_ov`.
 *
 * Only Order=0 (shared L0 candidate list from the upper traversal) is launched.
 */

constexpr int kNearL0Pad = 512;
constexpr int kNearChildCap = 16;

__device__ int q32_slot_dev(int warp, int lane) {
    const int iz = warp * 2 + (lane & 1);
    const int iy = (lane >> 1) & 3;
    const int ix = lane >> 3;
    return ix * 16 + iy * 4 + iz;
}

__device__ float q32_point_upper2(float best, float u2) {
    const float safe = safe_upper2(best);
    if (finite_f(u2) && finite_f(safe)) {
        return (u2 < safe) ? u2 : safe;
    }
    if (finite_f(u2)) {
        return u2;
    }
    return safe;
}

__device__ int q32_point_keep(float px, float py, float pz, const float blo[3], const float bhi[3], float best,
                              float u2) {
    const float ub2 = q32_point_upper2(best, u2);
    if (!finite_f(ub2)) {
        return 1;
    }
    const float d2 = point_box_l2_lo(px, py, pz, blo, bhi);
    return (d2 <= ub2) ? 1 : 0;
}

__device__ float q32_near_center_dist2(float cx, float cy, float cz, const float blo[3], const float bhi[3]) {
    const float dx = (cx < blo[0]) ? (blo[0] - cx) : ((cx > bhi[0]) ? (cx - bhi[0]) : 0.f);
    const float dy = (cy < blo[1]) ? (blo[1] - cy) : ((cy > bhi[1]) ? (cy - bhi[1]) : 0.f);
    const float dz = (cz < blo[2]) ? (blo[2] - cz) : ((cz > bhi[2]) ? (cz - bhi[2]) : 0.f);
    return dx * dx + dy * dy + dz * dz;
}

__device__ int q32_near_less(float ka, int ia, float kb, int ib) {
    const int ra = finite_f(ka) ? 0 : 1;
    const int rb = finite_f(kb) ? 0 : 1;
    if (ra != rb) {
        return ra < rb;
    }
    if (ra == 0 && ka != kb) {
        return ka < kb;
    }
    return ia < ib;
}

__device__ void q32_near_group_center(int p, int warp, const float *qx, const float *qy, const float *qz, float &cx,
                                      float &cy, float &cz) {
    float lo0 = qx[p * kPointsPerPackage + q32_slot_dev(warp, 0)];
    float lo1 = qy[p * kPointsPerPackage + q32_slot_dev(warp, 0)];
    float lo2 = qz[p * kPointsPerPackage + q32_slot_dev(warp, 0)];
    float hi0 = lo0, hi1 = lo1, hi2 = lo2;
    for (int i = 1; i < 32; ++i) {
        const int qj = p * kPointsPerPackage + q32_slot_dev(warp, i);
        lo0 = fminf(lo0, qx[qj]);
        lo1 = fminf(lo1, qy[qj]);
        lo2 = fminf(lo2, qz[qj]);
        hi0 = fmaxf(hi0, qx[qj]);
        hi1 = fmaxf(hi1, qy[qj]);
        hi2 = fmaxf(hi2, qz[qj]);
    }
    cx = 0.5f * (lo0 + hi0);
    cy = 0.5f * (lo1 + hi1);
    cz = 0.5f * (lo2 + hi2);
}

template <int Order, int STACK, bool Stats, bool Bound, bool CycleSample, bool HitTrace = false>
__global__ void k_l0_lower_q32_near(const TreeNode *nodes, int node_count, const std::uint32_t *buf, int cap,
                                    const int *lens, const float *u2, const float *v0x, const float *v0y,
                                    const float *v0z, const float *v1x, const float *v1y, const float *v1z,
                                    const float *v2x, const float *v2y, const float *v2z, const std::uint32_t *orig,
                                    const float *qx, const float *qy, const float *qz, const std::uint32_t *packed_of,
                                    int packed_n, const int *tc_orig, ClosestHit *out, TraversePkgWork *work, int *lower_ov,
                                    const int *block_to_pkg, LowerGroupWork *groups, LowerPassRec *pass,
                                    int pass_cap, int *pass_n, LowerVisitRec *visits, int visit_cap, int *visit_n,
                                    NearSortGroup *sort_stats, NearPointBound *pt_bound, NearWarpBound *wp_bound,
                                    NearHitRec *hit_recs, int hit_cap, int *hit_n, int n_pkg) {
    (void)n_pkg;
    const int p = block_to_pkg[blockIdx.x];
    const int tid = static_cast<int>(threadIdx.x);
    const int warp = tid >> 5;
    const int lane = tid & 31;
    const int local = q32_slot_dev(warp, lane);
    __shared__ float s0x[2][kLeafCap], s0y[2][kLeafCap], s0z[2][kLeafCap];
    __shared__ float s1x[2][kLeafCap], s1y[2][kLeafCap], s1z[2][kLeafCap];
    __shared__ float s2x[2][kLeafCap], s2y[2][kLeafCap], s2z[2][kLeafCap];
    __shared__ std::uint32_t sid[2][kLeafCap];
    __shared__ float t0x[2], t0y[2], t0z[2], t1x[2], t1y[2], t1z[2], t2x[2], t2y[2], t2z[2];
    __shared__ std::uint32_t tcid[2];
    __shared__ int have_tc[2];
    __shared__ int sh_node[2], sh_kind[2], sh_count[2], sh_begin[2], sh_sp[2], sh_ov[2], sh_entry[2], sh_passn[2],
        sh_maxsp[2], sh_yes[2], sh_visitn[2], sh_any[2];
    __shared__ int sh_stack[2][STACK];
    __shared__ float wlo[2][3], whi[2][3];
    __shared__ float sh_cx[2], sh_cy[2], sh_cz[2];
    __shared__ unsigned long long sh_hist[2][33];
    __shared__ int sh_cid[2][kNearChildCap];
    __shared__ float sh_ckey[2][kNearChildCap];
    __shared__ int sh_cord[2][kNearChildCap];
    const int qi = p * kPointsPerPackage + local;
    const float px = qx[qi];
    const float py = qy[qi];
    const float pz = qz[qi];
    const float uu2 = u2[p];
    if (lane == 0) {
        have_tc[warp] = 0;
        tcid[warp] = kInvalidTriangle;
        sh_ov[warp] = 0;
        sh_passn[warp] = 0;
        sh_maxsp[warp] = 0;
        sh_visitn[warp] = 0;
        float lo3[3] = {qx[p * kPointsPerPackage + q32_slot_dev(warp, 0)],
                        qy[p * kPointsPerPackage + q32_slot_dev(warp, 0)],
                        qz[p * kPointsPerPackage + q32_slot_dev(warp, 0)]};
        float hi3[3] = {lo3[0], lo3[1], lo3[2]};
        for (int i = 1; i < 32; ++i) {
            const int sl = q32_slot_dev(warp, i);
            const int qj = p * kPointsPerPackage + sl;
            lo3[0] = fminf(lo3[0], qx[qj]);
            lo3[1] = fminf(lo3[1], qy[qj]);
            lo3[2] = fminf(lo3[2], qz[qj]);
            hi3[0] = fmaxf(hi3[0], qx[qj]);
            hi3[1] = fmaxf(hi3[1], qy[qj]);
            hi3[2] = fmaxf(hi3[2], qz[qj]);
        }
        sh_cx[warp] = 0.5f * (lo3[0] + hi3[0]);
        sh_cy[warp] = 0.5f * (lo3[1] + hi3[1]);
        sh_cz[warp] = 0.5f * (lo3[2] + hi3[2]);
        for (int a = 0; a < 3; ++a) {
            wlo[warp][a] = bump_down(lo3[a]);
            whi[warp][a] = bump_up(hi3[a]);
        }
        const int orig_id = tc_orig ? tc_orig[p] : -1;
        if (orig_id >= 0 && packed_of && orig_id < packed_n) {
            const std::uint32_t gidx = packed_of[orig_id];
            if (gidx != kInvalidTriangle) {
                t0x[warp] = v0x[gidx];
                t0y[warp] = v0y[gidx];
                t0z[warp] = v0z[gidx];
                t1x[warp] = v1x[gidx];
                t1y[warp] = v1y[gidx];
                t1z[warp] = v1z[gidx];
                t2x[warp] = v2x[gidx];
                t2y[warp] = v2y[gidx];
                t2z[warp] = v2z[gidx];
                tcid[warp] = static_cast<std::uint32_t>(orig_id);
                have_tc[warp] = 1;
            }
        }
    }
    if (lane < 32) {
        sh_hist[warp][lane] = 0;
    }
    if (lane == 0) {
        sh_hist[warp][32] = 0;
    }
    __syncwarp();
    std::uint64_t warp_syncs = 1, warp_votes = 0, warp_reduces = 0;
    float best = std::numeric_limits<float>::infinity();
    std::uint32_t best_id = kInvalidTriangle;
    unsigned int feat = 6;
    std::uint64_t tc_tests = 0;
#if defined(AGPU_P0_COUNT)
    P0PointRec p0{};
    p0.u2 = uu2;
    p0.snap_d2[0] = -1.0f;
    auto p0_after_eval = [&](float prev, std::uint32_t prev_id) {
        p0.pt_tests += 1;
        const unsigned k = p0.pt_tests;
        if (best < prev) {
            p0.tighten += 1;
            p0.last_tighten_k = k;
            if (p0.first_finite_k == 0xffffffffu && finite_f(best)) {
                p0.first_finite_k = k;
                p0.first_finite_d2 = best;
            }
            if (p0.event_n < 12) {
                p0.event_k[p0.event_n] = k;
                p0.event_d2[p0.event_n] = best;
                p0.event_n += 1;
            }
        } else if (best == prev && best_id != prev_id) {
            p0.tie_replace += 1;
        }
        p0_note_snap(p0.snap_d2, k, finite_f(best) ? best : -1.0f);
    };
#endif
    auto consider_hit = [&](float ax, float ay, float az, float bx, float by, float bz, float cx, float cy, float cz,
                            std::uint32_t orig_id) {
#if defined(AGPU_P0_COUNT)
        const float p0_prev = best;
        const std::uint32_t p0_prev_id = best_id;
#endif
        if (HitTrace) {
            const float prev = best;
            const std::uint32_t prev_id = best_id;
            const unsigned int prev_feat = feat;
            consider(px, py, pz, ax, ay, az, bx, by, bz, cx, cy, cz, orig_id, best, best_id, feat);
            if (hit_recs && hit_n && hit_cap > 0 && (best != prev || best_id != prev_id || feat != prev_feat)) {
                const int slot = atomicAdd(&hit_n[qi], 1);
                if (slot < hit_cap) {
                    NearHitRec rec{};
                    rec.package_index = p;
                    rec.local = local;
                    rec.seq = slot;
                    rec.tested_orig = orig_id;
                    rec.best_id = best_id;
                    rec.dist2 = best;
                    rec.feature = feat;
                    hit_recs[static_cast<std::size_t>(qi) * static_cast<std::size_t>(hit_cap) +
                             static_cast<std::size_t>(slot)] = rec;
                }
            }
        } else {
            consider(px, py, pz, ax, ay, az, bx, by, bz, cx, cy, cz, orig_id, best, best_id, feat);
        }
#if defined(AGPU_P0_COUNT)
        p0_after_eval(p0_prev, p0_prev_id);
        if (d_p1_conv != nullptr && d_p1_dstar != nullptr) {
            P1ConvRec &c = d_p1_conv[qi];
            c.pt_tests = p0.pt_tests;
            const float dstar = d_p1_dstar[qi];
            const float U = finite_f(best) ? sqrtf(fmaxf(best, 0.0f)) : 1e30f;
            if (c.init_u < 0.0f && p0.pt_tests == 1) {
                c.init_u = U;
            }
            if (finite_f(best) && c.first_finite_k == 0xffffffffu) {
                c.first_finite_k = p0.pt_tests;
                c.first_u = U;
            }
            if (best < p0_prev) {
                c.tighten += 1;
            }
            const float h = d_p1_h;
            auto hit = [&](float alpha) {
                return U <= alpha * dstar + 1e-5f * (h + fabsf(dstar));
            };
            if (dstar >= 0.0f && finite_f(dstar)) {
                if (c.k_2x == 0xffffffffu && hit(2.0f)) c.k_2x = p0.pt_tests;
                if (c.k_11 == 0xffffffffu && hit(1.1f)) c.k_11 = p0.pt_tests;
                if (c.k_101 == 0xffffffffu && hit(1.01f)) c.k_101 = p0.pt_tests;
                const float tol = 1e-5f * (h + fabsf(dstar));
                if (c.k_tol == 0xffffffffu && U <= dstar + tol) c.k_tol = p0.pt_tests;
            }
            if (c.k_11 != 0xffffffffu && p0.pt_tests > c.k_11) {
                c.work_after_11 = p0.pt_tests - c.k_11;
            }
        }
#endif
    };
    if (have_tc[warp]) {
        consider_hit(t0x[warp], t0y[warp], t0z[warp], t1x[warp], t1y[warp], t1z[warp], t2x[warp], t2y[warp], t2z[warp],
                     tcid[warp]);
        tc_tests = 1;
    }
    const float ub_init = q32_point_upper2(best, uu2);
#if defined(AGPU_P0_COUNT)
    p0.init_d2 = finite_f(best) ? best : -1.0f;
    if (finite_f(best) && p0.first_finite_k == 0xffffffffu) {
        p0.first_finite_k = p0.pt_tests;
        p0.first_finite_d2 = best;
    }
    p0_note_snap(p0.snap_d2, p0.pt_tests, finite_f(best) ? best : -1.0f);
#endif
    float ub_32 = ub_init, ub_128 = ub_init, ub_512 = ub_init;
    int pops = 0;
    int first_tighten = -1;
    int done_32 = 0, done_128 = 0, done_512 = 0;
    std::uint64_t local_tests = tc_tests;
    std::uint64_t internal = 0, leaf_aabb = 0, votes = 0, yes_points = 0, rej_u2 = 0, rej_dyn = 0, pass_leaf = 0,
                  loaded = 0, batches = 0, parent_pts = 0, parent_vote = 0, internal_expand = 0, internal_reject = 0,
                  leaf_reject = 0;
    std::uint64_t sort_calls = 0, sort_keys = 0, sort_cmps = 0, sort_aabb = 0, sort_cycles = 0;
    int sort_n_max = 0;
    const int nentry = lens[p];
    const std::uint32_t *entries =
        (Order == 1) ? (buf + (static_cast<std::size_t>(p) * 2u + static_cast<std::size_t>(warp)) *
                                  static_cast<std::size_t>(cap))
                     : (buf + static_cast<std::size_t>(p) * static_cast<std::size_t>(cap));
    const float lo[3] = {wlo[warp][0], wlo[warp][1], wlo[warp][2]};
    const float hi[3] = {whi[warp][0], whi[warp][1], whi[warp][2]};
    auto sample_bound = [&]() {
        const float ub = q32_point_upper2(best, uu2);
        if (first_tighten < 0 && finite_f(ub) && (!finite_f(ub_init) || ub < ub_init)) {
            first_tighten = pops;
        }
        if (pops == 32) {
            ub_32 = ub;
        }
        if (pops == 128) {
            ub_128 = ub;
        }
        if (pops == 512) {
            ub_512 = ub;
        }
    };
    for (int e = 0; e < nentry; ++e) {
        if (lane == 0) {
            sh_entry[warp] = static_cast<int>(entries[e]);
            sh_stack[warp][0] = sh_entry[warp];
            sh_sp[warp] = 1;
            if (sh_maxsp[warp] < 1) {
                sh_maxsp[warp] = 1;
            }
        }
        __syncwarp();
        ++warp_syncs;
        while (true) {
            __syncwarp();
            ++warp_syncs;
            if (lane == 0) {
                sh_kind[warp] = 0;
                if (sh_sp[warp] <= 0) {
                    sh_kind[warp] = 3;
                } else {
                    const int nid = sh_stack[warp][sh_sp[warp] - 1];
                    --sh_sp[warp];
                    sh_node[warp] = nid;
                    if (nid < 0 || nid >= node_count) {
                        sh_ov[warp] = 1;
                        sh_kind[warp] = 3;
                    } else {
                        const TreeNode nd = nodes[nid];
                        const bool is_leaf = nd.tri_count > 0;
                        if (!is_leaf) {
                            ++internal;
                            if (Stats && visits) {
                                if (sh_visitn[warp] < visit_cap) {
                                    LowerVisitRec rec{};
                                    rec.package_index = p;
                                    rec.group_id = warp;
                                    rec.node_id = nid;
                                    rec.kind = 0;
                                    visits[static_cast<std::size_t>(p * 2 + warp) * static_cast<std::size_t>(visit_cap) +
                                           static_cast<std::size_t>(sh_visitn[warp])] = rec;
                                }
                                ++sh_visitn[warp];
                            }
                            sh_kind[warp] = 2;
                        } else {
                            ++leaf_aabb;
                            if (Stats && visits) {
                                if (sh_visitn[warp] < visit_cap) {
                                    LowerVisitRec rec{};
                                    rec.package_index = p;
                                    rec.group_id = warp;
                                    rec.node_id = nid;
                                    rec.kind = 1;
                                    visits[static_cast<std::size_t>(p * 2 + warp) * static_cast<std::size_t>(visit_cap) +
                                           static_cast<std::size_t>(sh_visitn[warp])] = rec;
                                }
                                ++sh_visitn[warp];
                            }
                            if (reject_box(lo, hi, nd.aabb.lo, nd.aabb.hi, uu2)) {
                                ++rej_u2;
                                ++leaf_reject;
                                sh_kind[warp] = 0;
                            } else {
                                sh_kind[warp] = 1;
                                sh_count[warp] = static_cast<int>(nd.tri_count);
                                sh_begin[warp] = static_cast<int>(nd.tri_begin);
                            }
                        }
                    }
                }
            }
            __syncwarp();
            ++warp_syncs;
            const int kind_now = sh_kind[warp];
            const int node_now = sh_node[warp];
            const int count_now = sh_count[warp];
            const int begin_now = sh_begin[warp];
            __syncwarp();
            ++warp_syncs;
            if (kind_now == 3) {
                break;
            }
            if (kind_now == 2) {
                const TreeNode nd = nodes[node_now];
#if defined(AGPU_P0_COUNT)
                p0.node_checks += 1;
                p0.aabb_tests += 1;
#endif
                const int keep = q32_point_keep(px, py, pz, nd.aabb.lo, nd.aabb.hi, best, uu2);
                const int any = __any_sync(0xffffffff, keep);
                ++parent_pts;
                ++warp_votes;
                if (lane == 0) {
                    ++parent_vote;
                    sh_any[warp] = any;
                    if (!any) {
                        ++internal_reject;
                        const float d2 = box_box_l2_lo(lo, hi, nd.aabb.lo, nd.aabb.hi);
                        if (d2 > uu2) {
                            ++rej_u2;
                        } else {
                            ++rej_dyn;
                        }
                    } else if (nd.child_count == 0) {
                    } else if (sh_sp[warp] + static_cast<int>(nd.child_count) > STACK) {
                        sh_ov[warp] = 1;
                        sh_kind[warp] = 3;
                    } else {
                        const int kch = static_cast<int>(nd.child_count);
                        if (Order == 2 && kch >= 2 && kch <= kNearChildCap) {
                            unsigned long long t0 = 0;
                            if (CycleSample) {
                                t0 = clock64();
                            }
                            for (int c = 0; c < kch; ++c) {
                                const int cid = static_cast<int>(nd.child_begin) + c;
                                sh_cid[warp][c] = cid;
                                sh_cord[warp][c] = c;
                                float key = std::numeric_limits<float>::infinity();
                                if (cid >= 0 && cid < node_count) {
                                    const TreeNode ch = nodes[cid];
                                    key = q32_near_center_dist2(sh_cx[warp], sh_cy[warp], sh_cz[warp], ch.aabb.lo,
                                                                ch.aabb.hi);
                                    ++sort_aabb;
                                }
                                sh_ckey[warp][c] = key;
                                ++sort_keys;
                            }
                            for (int i = 1; i < kch; ++i) {
                                int j = i;
                                while (j > 0) {
                                    ++sort_cmps;
                                    if (q32_near_less(sh_ckey[warp][j], sh_cord[warp][j], sh_ckey[warp][j - 1],
                                                      sh_cord[warp][j - 1])) {
                                        const float tk = sh_ckey[warp][j];
                                        sh_ckey[warp][j] = sh_ckey[warp][j - 1];
                                        sh_ckey[warp][j - 1] = tk;
                                        const int to = sh_cord[warp][j];
                                        sh_cord[warp][j] = sh_cord[warp][j - 1];
                                        sh_cord[warp][j - 1] = to;
                                        const int ti = sh_cid[warp][j];
                                        sh_cid[warp][j] = sh_cid[warp][j - 1];
                                        sh_cid[warp][j - 1] = ti;
                                        --j;
                                    } else {
                                        break;
                                    }
                                }
                            }
                            for (int c = kch - 1; c >= 0; --c) {
                                sh_stack[warp][sh_sp[warp]++] = sh_cid[warp][c];
                            }
                            ++sort_calls;
                            if (kch > sort_n_max) {
                                sort_n_max = kch;
                            }
                            if (CycleSample) {
                                sort_cycles += clock64() - t0;
                            }
                        } else {
                            for (int c = kch - 1; c >= 0; --c) {
                                sh_stack[warp][sh_sp[warp]++] = static_cast<int>(nd.child_begin) + c;
                            }
                        }
                        if (sh_sp[warp] > sh_maxsp[warp]) {
                            sh_maxsp[warp] = sh_sp[warp];
                        }
                        ++internal_expand;
                    }
                }
                __syncwarp();
                ++warp_syncs;
                if (sh_kind[warp] == 3) {
                    break;
                }
                if (Bound) {
                    ++pops;
                    sample_bound();
                }
                continue;
            }
            if (kind_now != 1) {
                if (Bound && kind_now == 0) {
                    ++pops;
                    sample_bound();
                }
                continue;
            }
            const TreeNode nleaf = nodes[node_now];
#if defined(AGPU_P0_COUNT)
            p0.node_checks += 1;
            p0.aabb_tests += 1;
            p0.leaf_visits += 1;
#endif
            const float d2 = point_box_l2_lo(px, py, pz, nleaf.aabb.lo, nleaf.aabb.hi);
            const float ub2 = safe_upper2(best);
            const int need_i = (d2 <= ub2) ? 1 : 0;
            const unsigned mask = __ballot_sync(0xffffffff, need_i);
            const int warp_need = mask != 0;
            ++warp_votes;
            const int yes = __popc(mask);
            if (lane == 0) {
                ++votes;
                yes_points += static_cast<std::uint64_t>(yes);
                sh_yes[warp] = yes;
            }
            if (warp_need) {
                const int count = count_now;
                if (lane == 0) {
                    ++pass_leaf;
                    loaded += static_cast<std::uint64_t>(count);
                    if (Stats && pass && sh_passn[warp] < pass_cap) {
                        LowerPassRec rec{};
                        rec.package_index = p;
                        rec.group_id = warp;
                        rec.consume_seq = sh_passn[warp];
                        rec.entry_id = sh_entry[warp];
                        rec.leaf_id = node_now;
                        rec.tri_begin = begin_now;
                        rec.tri_count = count;
                        rec.yes_points = sh_yes[warp];
                        rec.active_lanes = sh_yes[warp];
                        pass[static_cast<std::size_t>(p * 2 + warp) * static_cast<std::size_t>(pass_cap) +
                             static_cast<std::size_t>(sh_passn[warp])] = rec;
                    }
                    ++sh_passn[warp];
                    if (yes >= 0 && yes <= 32) {
                        sh_hist[warp][yes] += 1;
                    }
                }
                for (int base = 0; base < count; base += kLeafCap) {
                    const int nload = (count - base) < kLeafCap ? (count - base) : kLeafCap;
                    if (lane < nload) {
                        const std::uint32_t gidx = static_cast<std::uint32_t>(begin_now + base + lane);
                        s0x[warp][lane] = v0x[gidx];
                        s0y[warp][lane] = v0y[gidx];
                        s0z[warp][lane] = v0z[gidx];
                        s1x[warp][lane] = v1x[gidx];
                        s1y[warp][lane] = v1y[gidx];
                        s1z[warp][lane] = v1z[gidx];
                        s2x[warp][lane] = v2x[gidx];
                        s2y[warp][lane] = v2y[gidx];
                        s2z[warp][lane] = v2z[gidx];
                        sid[warp][lane] = orig[gidx];
                    }
                    __syncwarp();
                    ++warp_syncs;
                    if (lane == 0) {
                        ++batches;
                    }
                    if (need_i) {
                        for (int t = 0; t < nload; ++t) {
                            consider_hit(s0x[warp][t], s0y[warp][t], s0z[warp][t], s1x[warp][t], s1y[warp][t],
                                         s1z[warp][t], s2x[warp][t], s2y[warp][t], s2z[warp][t], sid[warp][t]);
                            ++local_tests;
                        }
                    }
                    __syncwarp();
                    ++warp_syncs;
                }
            }
            if (Bound) {
                ++pops;
                sample_bound();
            }
        }
    }
    const float ub_end = q32_point_upper2(best, uu2);
    if (pops < 32) {
        ub_32 = ub_end;
        done_32 = 1;
    }
    if (pops < 128) {
        ub_128 = ub_end;
        done_128 = 1;
    }
    if (pops < 512) {
        ub_512 = ub_end;
        done_512 = 1;
    }
    if (first_tighten < 0 && finite_f(ub_end) && (!finite_f(ub_init) || ub_end < ub_init)) {
        first_tighten = pops;
    }
    out[qi].dist2 = best;
    out[qi].orig_id = best_id;
    out[qi].feature = feat;
#if defined(AGPU_P0_COUNT)
    p0.best_d2 = finite_f(best) ? best : -1.0f;
    p0.first_final_k = p0.last_tighten_k;
    p0_fill_snaps_after(p0.snap_d2, 0, p0.best_d2);
    if (d_s1_p0 != nullptr) {
        d_s1_p0[qi] = p0;
    }
    if (d_p1_conv != nullptr && d_p1_dstar != nullptr) {
        P1ConvRec &c = d_p1_conv[qi];
        c.dstar = d_p1_dstar[qi];
        c.pt_tests = p0.pt_tests;
        if (!(c.dstar >= 0.0f) || !finite_f(c.dstar)) {
            c.flags |= 2u;
        } else if (c.dstar <= 1e-6f) {
            c.flags |= 1u;
        }
        if (c.k_11 == 0xffffffffu) {
            c.flags |= 4u;
        }
    }
#endif
    __shared__ std::uint64_t sh_tests[2][32];
    __shared__ std::uint64_t sh_parent_pts[2][32];
    __shared__ int sh_first[2][32];
    sh_tests[warp][lane] = local_tests;
    sh_parent_pts[warp][lane] = parent_pts;
    sh_first[warp][lane] = first_tighten;
    __syncwarp();
    ++warp_syncs;
    if (Bound && pt_bound) {
        NearPointBound rec{};
        rec.package_index = p;
        rec.local = local;
        rec.group_id = warp;
        rec.ub_init = ub_init;
        rec.ub_32 = ub_32;
        rec.ub_128 = ub_128;
        rec.ub_512 = ub_512;
        rec.ub_end = ub_end;
        rec.pops = pops;
        rec.first_tighten_pops = first_tighten;
        rec.done_32 = done_32;
        rec.done_128 = done_128;
        rec.done_512 = done_512;
        pt_bound[qi] = rec;
    }
    if (lane == 0) {
        std::uint64_t s = 0;
        std::uint64_t tc_sum = 0;
        std::uint64_t parent_pts_sum = 0;
        int warp_first = -1;
        for (int i = 0; i < 32; ++i) {
            s += sh_tests[warp][i];
            parent_pts_sum += sh_parent_pts[warp][i];
            tc_sum += have_tc[warp] ? 1 : 0;
            if (sh_first[warp][i] >= 0 && (warp_first < 0 || sh_first[warp][i] < warp_first)) {
                warp_first = sh_first[warp][i];
            }
        }
        if (work) {
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].lower_internal),
                      static_cast<unsigned long long>(internal));
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].lower_leaf_vote),
                      static_cast<unsigned long long>(votes));
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].lower_reject_u2),
                      static_cast<unsigned long long>(rej_u2));
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].lower_reject_dyn),
                      static_cast<unsigned long long>(rej_dyn));
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].lower_pass_leaf),
                      static_cast<unsigned long long>(pass_leaf));
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].loaded_tris),
                      static_cast<unsigned long long>(loaded));
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].load_batches),
                      static_cast<unsigned long long>(batches));
            atomicAdd(reinterpret_cast<unsigned long long *>(&work[p].pt_tests), static_cast<unsigned long long>(s));
            if (sh_ov[warp]) {
                atomicExch(&work[p].overflow, 1);
            }
        }
        if (lower_ov && sh_ov[warp]) {
            atomicExch(&lower_ov[p], 1);
        }
        if (Stats && groups) {
            LowerGroupWork g{};
            g.package_index = p;
            g.group_id = warp;
            g.internal = internal;
            g.leaf_aabb = leaf_aabb;
            g.votes = votes;
            g.yes_points = yes_points;
            g.pass_leaf = pass_leaf;
            g.reject_u2 = rej_u2;
            g.reject_dyn = rej_dyn;
            g.loaded_tris = loaded;
            g.load_batches = batches;
            g.pt_tests = s;
            g.tc_tests = tc_sum;
            g.refresh = 0;
            g.warp_sync = warp_syncs;
            g.warp_vote = warp_votes;
            g.warp_reduce = warp_reduces;
            g.parent_point_tests = parent_pts_sum;
            g.parent_vote = parent_vote;
            g.internal_expand = internal_expand;
            g.internal_reject = internal_reject;
            g.leaf_reject = leaf_reject;
            g.overflow = sh_ov[warp];
            g.max_stack = sh_maxsp[warp];
            g.stack_cap = STACK;
            for (int i = 0; i <= 32; ++i) {
                g.active_hist[i] = sh_hist[warp][i];
            }
            groups[p * 2 + warp] = g;
        }
        if (Stats && pass_n) {
            pass_n[p * 2 + warp] = sh_passn[warp];
        }
        if (Stats && visit_n) {
            visit_n[p * 2 + warp] = sh_visitn[warp];
        }
        if (sort_stats && Order == 2) {
            NearSortGroup sg{};
            sg.package_index = p;
            sg.group_id = warp;
            sg.n_in = sort_n_max;
            sg.sort_calls = static_cast<int>(sort_calls);
            sg.keys = sort_keys;
            sg.cmps = sort_cmps;
            sg.aabb_reads = sort_aabb;
            sg.cycles = sort_cycles;
            sort_stats[p * 2 + warp] = sg;
        }
        if (Bound && wp_bound) {
            NearWarpBound wb{};
            wb.package_index = p;
            wb.group_id = warp;
            wb.pops = pops;
            wb.done_32 = done_32;
            wb.done_128 = done_128;
            wb.done_512 = done_512;
            wb.first_tighten_pops = warp_first;
            wp_bound[p * 2 + warp] = wb;
        }
    }
}

template <int Order, int STACK, bool Stats, bool Bound, bool CycleSample, bool HitTrace = false>
void launch_q32_near(int n_pkg, const TreeNode *nodes, int node_count, const std::uint32_t *buf, int cap, const int *lens,
                     const float *u2, const float *v0x, const float *v0y, const float *v0z, const float *v1x,
                     const float *v1y, const float *v1z, const float *v2x, const float *v2y, const float *v2z,
                     const std::uint32_t *orig, const float *qx, const float *qy, const float *qz,
                     const std::uint32_t *packed_of, int packed_n, const int *tc_orig, ClosestHit *out, TraversePkgWork *work,
                     int *lower_ov, const int *block_to_pkg, LowerGroupWork *groups, LowerPassRec *pass,
                     int pass_cap, int *pass_n, LowerVisitRec *visits, int visit_cap, int *visit_n,
                     NearSortGroup *sort_stats, NearPointBound *pt_bound, NearWarpBound *wp_bound,
                     NearHitRec *hit_recs = nullptr, int hit_cap = 0, int *hit_n = nullptr) {
    k_l0_lower_q32_near<Order, STACK, Stats, Bound, CycleSample, HitTrace><<<n_pkg, kPointsPerPackage>>>(
        nodes, node_count, buf, cap, lens, u2, v0x, v0y, v0z, v1x, v1y, v1z, v2x, v2y, v2z, orig, qx, qy, qz, packed_of,
        packed_n, tc_orig, out, work, lower_ov, block_to_pkg, groups, pass, pass_cap, pass_n, visits, visit_cap, visit_n,
        sort_stats, pt_bound, wp_bound, hit_recs, hit_cap, hit_n, n_pkg);
}



