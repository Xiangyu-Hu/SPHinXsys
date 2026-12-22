
#include "query_kernel.h"

#include "sycl_geometry.hpp"

#include <chrono>
#include <stdexcept>

namespace cell_detail {
namespace {

double elapsed(std::chrono::steady_clock::time_point started) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
}

template <typename Kernel>
sycl::event for_n(sycl::queue &queue, int count, Kernel kernel) {
    return queue.parallel_for(sycl::range<1>(static_cast<std::size_t>(count)), [=](sycl::id<1> id) {
        kernel(static_cast<int>(id[0]));
    });
}

int tile_count(const sycl::queue &queue) {
    const std::size_t local = queue.get_device().get_info<sycl::info::device::local_mem_size>();
    const std::size_t budget = local > 4096 ? local - 4096 : local / 2;
    const std::size_t per_triangle = 9 * sizeof(float) + sizeof(int);
    int tile = static_cast<int>(budget / per_triangle);
    if (tile > 32) {
        tile = 32;
    }
    if (tile < 1) {
        tile = 1;
    }
    return tile;
}

} // namespace

void throw_if_empty(sycl::queue &queue, int *empty_error) {
    int flag = 0;
    queue.memcpy(&flag, empty_error, sizeof(int)).wait();
    if (flag != 0) {
        throw std::runtime_error("查询点所在的最粗层格子没有候选三角形");
    }
}

double launch_package_query(sycl::queue &queue, SyclQueryMode mode, const QueryLaunch &launch, const SyclLevel &level) {
    const int active = level.package_count - 2;
    if (active <= 0) {
        return 0.0;
    }
    const auto started = std::chrono::steady_clock::now();
    if (mode == SyclQueryMode::Direct) {
        for_n(queue, active * 64, [=](int index) {
                 const int package = index / 64 + 2;
                 const int data = index - (package - 2) * 64;
                 const Float3 point = data_point(level.grid, level.package_cell_x[package], level.package_cell_y[package],
                                                 level.package_cell_z[package], decode_x(data), decode_y(data),
                                                 decode_z(data));
                 int ix = 0;
                 int iy = 0;
                 int iz = 0;
                 cell_from_point(launch.coarse, point, ix, iy, iz);
                 Winner winner = blank_winner();
                 bool empty = false;
                 scan_list(launch, linear_cell(launch.coarse, ix, iy, iz), point, winner, empty);
                 float value = 0.0f;
                 int interface_id = 2;
                 write_phi(launch, point, winner, empty, value, interface_id);
                 level.phi[package * 64 + data] = value;
                 level.near_interface[package * 64 + data] = interface_id;
             })
            .wait();
        return elapsed(started);
    }

    const int tile = tile_count(queue);
    const auto max_group = queue.get_device().get_info<sycl::info::device::max_work_group_size>();
    if (max_group < 64) {
        throw std::runtime_error("设备的 work-group 小于 64");
    }
    queue.submit([&](sycl::handler &handler) {
            sycl::local_accessor<float, 1> ax(tile * 3, handler);
            sycl::local_accessor<float, 1> ay(tile * 3, handler);
            sycl::local_accessor<float, 1> az(tile * 3, handler);
            sycl::local_accessor<int, 1> triangle_ids(tile, handler);
            sycl::local_accessor<int, 1> cells(64, handler);
            handler.parallel_for(sycl::nd_range<1>(active * 64, 64), [=](sycl::nd_item<1> item) {
                const int lid = static_cast<int>(item.get_local_id(0));
                const int package = static_cast<int>(item.get_group(0)) + 2;
                const Float3 point = data_point(level.grid, level.package_cell_x[package], level.package_cell_y[package],
                                                level.package_cell_z[package], decode_x(lid), decode_y(lid),
                                                decode_z(lid));
                int ix = 0;
                int iy = 0;
                int iz = 0;
                cell_from_point(launch.coarse, point, ix, iy, iz);
                cells[lid] = linear_cell(launch.coarse, ix, iy, iz);
                item.barrier(sycl::access::fence_space::local_space);

                Winner winner = blank_winner();
                bool empty = false;
                for (int slot = 0; slot < 64; ++slot) {
                    const int cell = cells[slot];
                    bool first = true;
                    for (int earlier = 0; earlier < slot; ++earlier) {
                        if (cells[earlier] == cell) {
                            first = false;
                        }
                    }
                    if (!first) {
                        continue;
                    }
                    const int begin = launch.csr.offsets[cell];
                    const int end = launch.csr.offsets[cell + 1];
                    if (begin == end) {
                        if (cells[lid] == cell) {
                            empty = true;
                        }
                        continue;
                    }
                    for (int base = begin; base < end; base += tile) {
                        int count = end - base;
                        if (count > tile) {
                            count = tile;
                        }
                        if (lid < count) {
                            const int triangle = launch.csr.triangle_ids[base + lid];
                            const int a = launch.mesh.i0[triangle];
                            const int b = launch.mesh.i1[triangle];
                            const int c = launch.mesh.i2[triangle];
                            ax[lid * 3 + 0] = launch.mesh.x[a];
                            ay[lid * 3 + 0] = launch.mesh.y[a];
                            az[lid * 3 + 0] = launch.mesh.z[a];
                            ax[lid * 3 + 1] = launch.mesh.x[b];
                            ay[lid * 3 + 1] = launch.mesh.y[b];
                            az[lid * 3 + 1] = launch.mesh.z[b];
                            ax[lid * 3 + 2] = launch.mesh.x[c];
                            ay[lid * 3 + 2] = launch.mesh.y[c];
                            az[lid * 3 + 2] = launch.mesh.z[c];
                            triangle_ids[lid] = triangle;
                        }
                        item.barrier(sycl::access::fence_space::local_space);
                        if (cells[lid] == cell) {
                            for (int local = 0; local < count; ++local) {
                                consider_triangle(point, float3_of(ax[local * 3], ay[local * 3], az[local * 3]),
                                                  float3_of(ax[local * 3 + 1], ay[local * 3 + 1], az[local * 3 + 1]),
                                                  float3_of(ax[local * 3 + 2], ay[local * 3 + 2], az[local * 3 + 2]),
                                                  static_cast<unsigned int>(triangle_ids[local]), winner);
                            }
                        }
                        item.barrier(sycl::access::fence_space::local_space);
                    }
                }
                float value = 0.0f;
                int interface_id = 2;
                write_phi(launch, point, winner, empty, value, interface_id);
                level.phi[package * 64 + lid] = value;
                level.near_interface[package * 64 + lid] = interface_id;
            });
        })
        .wait();
    return elapsed(started);
}

double launch_center_query(sycl::queue &queue, const QueryLaunch &launch, SyclGrid fine, const int *cells, int count,
                           std::uint8_t *is_core) {
    if (count <= 0) {
        return 0.0;
    }
    const auto started = std::chrono::steady_clock::now();
    for_n(queue, count, [=](int index) {
             const int cell = cells[index];
             int ix = 0;
             int iy = 0;
             int iz = 0;
             cell_coordinates(fine, cell, ix, iy, iz);
             const Float3 point = cell_center_of(fine, ix, iy, iz);
             int cx = 0;
             int cy = 0;
             int cz = 0;
             cell_from_point(launch.coarse, point, cx, cy, cz);
             Winner winner = blank_winner();
             bool empty = false;
             scan_list(launch, linear_cell(launch.coarse, cx, cy, cz), point, winner, empty);
             if (empty) {
                 mark_empty(launch.empty_error);
                 return;
             }
             const float phi = signed_from_winner(launch.mesh, launch.normals, point, winner);
             if (sycl::fabs(phi) < fine.grid_spacing) {
                 is_core[cell] = 1;
             }
         })
        .wait();
    return elapsed(started);
}

double launch_point_query(sycl::queue &queue, SyclQueryMode mode, const QueryLaunch &launch, const float *px,
                          const float *py, const float *pz, int count, float *phi) {
    if (count <= 0) {
        return 0.0;
    }
    const auto started = std::chrono::steady_clock::now();
    if (mode == SyclQueryMode::Direct) {
        for_n(queue, count, [=](int index) {
                 const Float3 point = float3_of(px[index], py[index], pz[index]);
                 int ix = 0;
                 int iy = 0;
                 int iz = 0;
                 cell_from_point(launch.coarse, point, ix, iy, iz);
                 Winner winner = blank_winner();
                 bool empty = false;
                 scan_list(launch, linear_cell(launch.coarse, ix, iy, iz), point, winner, empty);
                 float value = 0.0f;
                 int interface_id = 2;
                 write_phi(launch, point, winner, empty, value, interface_id);
                 phi[index] = value;
             })
            .wait();
        return elapsed(started);
    }

    const int tile = tile_count(queue);
    const int groups = (count + 63) / 64;
    queue.submit([&](sycl::handler &handler) {
            sycl::local_accessor<float, 1> ax(tile * 3, handler);
            sycl::local_accessor<float, 1> ay(tile * 3, handler);
            sycl::local_accessor<float, 1> az(tile * 3, handler);
            sycl::local_accessor<int, 1> triangle_ids(tile, handler);
            sycl::local_accessor<int, 1> cells(64, handler);
            handler.parallel_for(sycl::nd_range<1>(groups * 64, 64), [=](sycl::nd_item<1> item) {
                const int lid = static_cast<int>(item.get_local_id(0));
                const int index = static_cast<int>(item.get_group(0)) * 64 + lid;
                const bool active = index < count;
                Float3 point = float3_of(0.0f, 0.0f, 0.0f);
                int cell = -1;
                if (active) {
                    point = float3_of(px[index], py[index], pz[index]);
                    int ix = 0;
                    int iy = 0;
                    int iz = 0;
                    cell_from_point(launch.coarse, point, ix, iy, iz);
                    cell = linear_cell(launch.coarse, ix, iy, iz);
                }
                cells[lid] = cell;
                item.barrier(sycl::access::fence_space::local_space);
                Winner winner = blank_winner();
                bool empty = false;
                for (int slot = 0; slot < 64; ++slot) {
                    const int slot_cell = cells[slot];
                    if (slot_cell < 0) {
                        continue;
                    }
                    bool first = true;
                    for (int earlier = 0; earlier < slot; ++earlier) {
                        if (cells[earlier] == slot_cell) {
                            first = false;
                        }
                    }
                    if (!first) {
                        continue;
                    }
                    const int begin = launch.csr.offsets[slot_cell];
                    const int end = launch.csr.offsets[slot_cell + 1];
                    if (begin == end) {
                        if (active && cells[lid] == slot_cell) {
                            empty = true;
                        }
                        continue;
                    }
                    for (int base = begin; base < end; base += tile) {
                        int width = end - base;
                        if (width > tile) {
                            width = tile;
                        }
                        if (lid < width) {
                            const int triangle = launch.csr.triangle_ids[base + lid];
                            const int a = launch.mesh.i0[triangle];
                            const int b = launch.mesh.i1[triangle];
                            const int c = launch.mesh.i2[triangle];
                            ax[lid * 3 + 0] = launch.mesh.x[a];
                            ay[lid * 3 + 0] = launch.mesh.y[a];
                            az[lid * 3 + 0] = launch.mesh.z[a];
                            ax[lid * 3 + 1] = launch.mesh.x[b];
                            ay[lid * 3 + 1] = launch.mesh.y[b];
                            az[lid * 3 + 1] = launch.mesh.z[b];
                            ax[lid * 3 + 2] = launch.mesh.x[c];
                            ay[lid * 3 + 2] = launch.mesh.y[c];
                            az[lid * 3 + 2] = launch.mesh.z[c];
                            triangle_ids[lid] = triangle;
                        }
                        item.barrier(sycl::access::fence_space::local_space);
                        if (active && cells[lid] == slot_cell) {
                            for (int local = 0; local < width; ++local) {
                                consider_triangle(point, float3_of(ax[local * 3], ay[local * 3], az[local * 3]),
                                                  float3_of(ax[local * 3 + 1], ay[local * 3 + 1], az[local * 3 + 1]),
                                                  float3_of(ax[local * 3 + 2], ay[local * 3 + 2], az[local * 3 + 2]),
                                                  static_cast<unsigned int>(triangle_ids[local]), winner);
                            }
                        }
                        item.barrier(sycl::access::fence_space::local_space);
                    }
                }
                if (active) {
                    float value = 0.0f;
                    int interface_id = 2;
                    write_phi(launch, point, winner, empty, value, interface_id);
                    phi[index] = value;
                }
            });
        })
        .wait();
    return elapsed(started);
}

} // namespace cell_detail
