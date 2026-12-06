/*************************************************************************
 *   Copyright (c) 2026 - 2026 Yichao Yu <yyc1992@gmail.com>             *
 *                                                                       *
 *   This library is free software; you can redistribute it and/or       *
 *   modify it under the terms of the GNU Lesser General Public          *
 *   License as published by the Free Software Foundation; either        *
 *   version 3.0 of the License, or (at your option) any later version.  *
 *                                                                       *
 *   This library is distributed in the hope that it will be useful,     *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of      *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU    *
 *   Lesser General Public License for more details.                     *
 *                                                                       *
 *   You should have received a copy of the GNU Lesser General Public    *
 *   License along with this library. If not,                            *
 *   see <http://www.gnu.org/licenses/>.                                 *
 *************************************************************************/

#define LLVM_DISABLE_ABI_BREAKING_CHECKS_ENFORCING 1

// Test `Manager::ExpSeq::get_nominal_output`

#include "../../lib/nacs-seq/builder.h"
#include "../../lib/nacs-seq/manager.h"

#include "../../lib/nacs-utils/streams.h"
#include "../../lib/nacs-utils/utils.h"

#include <new>

#include <catch2/catch.hpp>

#include <stdlib.h>
#include <string.h>

#include <deque>
#include <string>
#include <type_traits>
#include <vector>

using namespace NaCs;
using namespace NaCs::Seq;

using ChnOutput = Manager::ExpSeq::ChnOutput;

extern "C" {

ChnOutput *nacs_seq_manager_expseq_get_nominal_output(
    Manager::ExpSeq *expseq, uint64_t pts_per_ramp, size_t *sz);

}

namespace {

// The sequence time unit is 1ps.
constexpr int64_t us = 1000000;

static const char *const config_str =
    "tick_per_sec: 1000000000000\n"
    "devices:\n"
    "  NIDAQ:\n"
    "    backend: nidaq\n"
    "    config:\n"
    "      step_size: 2000000\n"
    "      clock_device: FPGA1\n"
    "  FPGA1:\n"
    "    backend: zynq\n"
    "    config:\n"
    "      start_ttl_chn: 0\n";

static Manager &manager()
{
    static Manager mgr;
    static Call init([&] {
        mgr.dummy_mode = true; // For the Zynq backend
        mgr.load_config_string(config_str);
    });
    return mgr;
}

struct ExpSeqDeleter {
    void operator()(Manager::ExpSeq *expseq) const
    {
        manager().free_sequence(expseq);
    }
};
using ExpSeqPtr = std::unique_ptr<Manager::ExpSeq,ExpSeqDeleter>;

struct ostream : uvector_ostream {
    using uvector_ostream::write;
    template<typename T>
    void write(T v)
    {
        static_assert(std::is_trivial_v<T>);
        write((const char*)&v, sizeof(T));
    }
    void write_string(const char *s)
    {
        write(s, strlen(s) + 1);
    }
    void append(ostream &other)
    {
        auto buf = other.get_buf();
        write((const char*)buf.data(), buf.size());
    }
};

// Write the serialized sequence for the builder.
// See `Builder::deserialize` for the format.
// Node, time and basic sequence IDs are all 1-based.
struct SeqWriter {
    struct BSeq {
        ostream times;
        uint32_t ntimes = 0;
        ostream outputs;
        uint32_t noutputs = 0;
        ostream branches;
        uint32_t nbranches = 0;
        uint32_t default_target = 0;
    };

    // Nodes
    uint32_t constant(double v)
    {
        m_nodes.write(Builder::OpCode::Identity);
        m_nodes.write(Builder::ArgType::ConstFloat64);
        m_nodes.write<double>(v);
        return ++m_nnodes;
    }
    uint32_t global(uint32_t id)
    {
        m_nodes.write(Builder::OpCode::Identity);
        m_nodes.write(Builder::ArgType::Global);
        m_nodes.write<uint32_t>(id);
        return ++m_nnodes;
    }
    // `start + slope * t` where `t` is the time since the start of the ramp.
    uint32_t linear_ramp(double start, double slope)
    {
        m_nodes.write(Builder::OpCode::Mul);
        m_nodes.write(Builder::ArgType::Arg);
        m_nodes.write<uint32_t>(0);
        m_nodes.write(Builder::ArgType::ConstFloat64);
        m_nodes.write<double>(slope);
        auto mul = ++m_nnodes;
        m_nodes.write(Builder::OpCode::Add);
        m_nodes.write(Builder::ArgType::Node);
        m_nodes.write<uint32_t>(mul);
        m_nodes.write(Builder::ArgType::ConstFloat64);
        m_nodes.write<double>(start);
        return ++m_nnodes;
    }

    // Channels, returns the channel ID
    uint32_t channel(const char *name, double defval)
    {
        m_chns.push_back(name);
        uint32_t id = (uint32_t)m_chns.size();
        m_defvals.emplace_back(id, defval);
        return id;
    }
    // Global slots
    uint32_t slot(IR::Type type)
    {
        m_slots.push_back(type);
        return uint32_t(m_slots.size() - 1);
    }

    // Basic sequences
    uint32_t bseq()
    {
        m_bseqs.emplace_back();
        return uint32_t(m_bseqs.size());
    }
    // Absolute time from the start of the basic sequence.
    // The time IDs are local to each basic sequence.
    uint32_t time(uint32_t bseq_id, uint32_t node)
    {
        auto &bseq = m_bseqs[bseq_id - 1];
        auto id = ++bseq.ntimes;
        bseq.times.write<uint8_t>((uint8_t)Sign::Pos);
        bseq.times.write<uint32_t>(id);
        bseq.times.write<uint32_t>(node);
        bseq.times.write<uint32_t>(0);
        return id;
    }
    // `len == 0` for a set pulse, `cond == 0` for unconditional pulse.
    void output(uint32_t bseq_id, uint32_t id, uint32_t time_id, uint32_t len,
                uint32_t val, uint32_t chn, uint32_t cond=0)
    {
        auto &bseq = m_bseqs[bseq_id - 1];
        bseq.outputs.write<uint32_t>(id);
        bseq.outputs.write<uint32_t>(time_id);
        bseq.outputs.write<uint32_t>(len);
        bseq.outputs.write<uint32_t>(val);
        bseq.outputs.write<uint32_t>(cond);
        bseq.outputs.write<uint32_t>(chn);
        bseq.noutputs++;
    }
    void default_target(uint32_t bseq_id, uint32_t target)
    {
        m_bseqs[bseq_id - 1].default_target = target;
    }

    ExpSeqPtr create_sequence()
    {
        ostream stm;
        // [version <0>: 1B]
        stm.write<uint8_t>(0);
        // [nnodes: 4B][nodes]
        stm.write<uint32_t>(m_nnodes);
        stm.append(m_nodes);
        // [nchns: 4B][[chnname: non-empty NUL-terminated string] x nchns]
        stm.write<uint32_t>((uint32_t)m_chns.size());
        for (auto &name: m_chns)
            stm.write_string(name.c_str());
        // [ndefvals: 4B][[chnid: 4B][Type: 1B][value: 1-8B] x ndefvals]
        stm.write<uint32_t>((uint32_t)m_defvals.size());
        for (auto [chn, val]: m_defvals) {
            stm.write<uint32_t>(chn);
            stm.write(IR::Type::Float64);
            stm.write<double>(val);
        }
        // [nslots: 4B][[Type: 1B] x nslots]
        stm.write<uint32_t>((uint32_t)m_slots.size());
        for (auto type: m_slots)
            stm.write(type);
        // [nnoramp: 4B][[chnid: 4B] x nnoramp]
        stm.write<uint32_t>(0);
        // [nbasicseqs: 4B][[Basic Sequence] x nbasicseqs]
        stm.write<uint32_t>((uint32_t)m_bseqs.size());
        for (auto &bseq: m_bseqs) {
            // [ntimes: 4B][[sign: 1B][id: 4B][delta_node: 4B][prev_id: 4B] x ntimes]
            stm.write<uint32_t>(bseq.ntimes);
            stm.append(bseq.times);
            // [nendtimes: 4B][[time_id: 4B] x nendtimes]
            stm.write<uint32_t>(0);
            // [ntimeorders: 4B][[sign: 1B][id: 4B][before_id: 4B][after_id: 4B] x ntimeorders]
            stm.write<uint32_t>(0);
            // [noutputs: 4B][[id: 4B][time_id: 4B][len: 4B][val: 4B][cond: 4B][chn: 4B] x noutputs]
            stm.write<uint32_t>(bseq.noutputs);
            stm.append(bseq.outputs);
            // [nmeasures: 4B][[id: 4B][time_id: 4B][chn: 4B] x nmeasures]
            stm.write<uint32_t>(0);
            // [nassigns: 4B][[assign_id: 4B][global_id: 4B][val: 4B] x nassigns]
            stm.write<uint32_t>(0);
            // [nbranches: 4B][[branch_id: 4B][target_id: 4B][cond: 4B] x nbranches]
            stm.write<uint32_t>(bseq.nbranches);
            stm.append(bseq.branches);
            // [default_target: 4B]
            stm.write<uint32_t>(bseq.default_target);
        }
        // [ndatas: 4B][[ndouble: 4B][data: 8B x ndouble] x ndatas]
        stm.write<uint32_t>(0);
        // [nbackenddatas: 4B][[device_name: NUL-terminated string]
        //                     [size: 4B][data: size B] x nbackenddatas]
        stm.write<uint32_t>(0);

        auto data = stm.get_buf();
        return ExpSeqPtr(manager().create_sequence(data.data(), data.size()));
    }

private:
    ostream m_nodes;
    uint32_t m_nnodes = 0;
    std::vector<std::string> m_chns;
    std::vector<std::pair<uint32_t,double>> m_defvals;
    std::vector<IR::Type> m_slots;
    std::deque<BSeq> m_bseqs; // `ostream` isn't movable
};

static void free_outputs(ChnOutput *outputs, size_t sz)
{
    for (size_t i = 0; i < sz; i++) {
        free(outputs[i].name);
        free(outputs[i].times);
        free(outputs[i].values);
        free(outputs[i].pulse_ids);
    }
    free(outputs);
}

struct Point {
    int64_t t;
    double v;
    uint32_t id; // -1 for points not from any pulse
};

struct Output {
    std::string name;
    std::vector<Point> pts;
};

static std::vector<Output> to_outputs(const ChnOutput *outputs, size_t sz)
{
    std::vector<Output> res;
    for (size_t i = 0; i < sz; i++) {
        auto &out = outputs[i];
        REQUIRE(out.name);
        REQUIRE(out.name_sz == strlen(out.name) + 1);
        REQUIRE(out.npts > 0);
        REQUIRE(out.times);
        REQUIRE(out.values);
        REQUIRE(out.pulse_ids);
        auto &chn = res.emplace_back();
        chn.name = out.name;
        for (size_t j = 0; j < out.npts; j++) {
            chn.pts.push_back(Point{out.times[j], out.values[j], out.pulse_ids[j]});
        }
    }
    return res;
}

static std::vector<Output> get_outputs(Manager::ExpSeq *expseq, uint64_t pts_per_ramp)
{
    size_t sz = 1234;
    auto outputs = expseq->get_nominal_output(pts_per_ramp, &sz);
    auto res = to_outputs(outputs, sz);
    free_outputs(outputs, sz);

    // The C API should return the same result.
    size_t sz_c = 1234;
    auto outputs_c = nacs_seq_manager_expseq_get_nominal_output(expseq, pts_per_ramp, &sz_c);
    REQUIRE(sz_c == sz);
    auto res_c = to_outputs(outputs_c, sz_c);
    free_outputs(outputs_c, sz_c);
    for (size_t i = 0; i < sz; i++) {
        INFO(i);
        REQUIRE(res[i].name == res_c[i].name);
        REQUIRE(res[i].pts.size() == res_c[i].pts.size());
        for (size_t j = 0; j < res[i].pts.size(); j++) {
            INFO(j);
            REQUIRE(res[i].pts[j].t == res_c[i].pts[j].t);
            REQUIRE(res[i].pts[j].v == res_c[i].pts[j].v);
            REQUIRE(res[i].pts[j].id == res_c[i].pts[j].id);
        }
    }

    return res;
}

static std::string dump_points(const std::vector<Point> &pts)
{
    std::string res;
    for (auto &pt: pts) {
        res += "{" + std::to_string(pt.t) + ", " + std::to_string(pt.v) + ", " +
            (pt.id == uint32_t(-1) ? std::string("no_id") : std::to_string(pt.id)) + "}\n";
    }
    return res;
}

static void check_output(const Output &out, const char *name, const std::vector<Point> &expected)
{
    INFO(name);
    INFO("Actual:\n" << dump_points(out.pts));
    REQUIRE(out.name == name);
    REQUIRE(out.pts.size() == expected.size());
    for (size_t i = 0; i < expected.size(); i++) {
        INFO(i);
        REQUIRE(out.pts[i].t == expected[i].t);
        REQUIRE(out.pts[i].v == Approx(expected[i].v).margin(1e-10));
        REQUIRE(out.pts[i].id == expected[i].id);
    }
}

// `start + slope * (t - t0)` sampled at `npts` evenly spaced points in `[t0, t0 + len]`.
static void add_linear_ramp(std::vector<Point> &pts, int64_t t0, int64_t len, int npts,
                            double start, double slope, uint32_t id)
{
    for (int i = 0; i < npts; i++) {
        int64_t dt = len * i / (npts - 1);
        pts.push_back(Point{t0 + dt, start + slope * double(dt), id});
    }
}

static void run_seq(Manager::ExpSeq *expseq, uint32_t next_id)
{
    expseq->start();
    REQUIRE(expseq->wait(20000)); // 20s timeout
    REQUIRE(expseq->post_run() == next_id);
}

constexpr uint32_t no_id = uint32_t(-1);

}

TEST_CASE("not_running") {
    SeqWriter writer;
    writer.channel("NIDAQ/Dev0/1", 1.0);
    auto bseq = writer.bseq();
    auto t = writer.time(bseq, writer.constant(100 * us));
    writer.output(bseq, 1, t, 0, writer.constant(3.0), 1);
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);

    // There's no current basic sequence before the sequence starts running.
    size_t sz = 1234;
    REQUIRE(expseq->get_nominal_output(10, &sz) == nullptr);
    REQUIRE(sz == 0);
    sz = 1234;
    REQUIRE(nacs_seq_manager_expseq_get_nominal_output(expseq.get(), 10, &sz) == nullptr);
    REQUIRE(sz == 0);
}

TEST_CASE("set_pulses") {
    SeqWriter writer;
    // Output for the channels are ordered by the channel ID.
    auto chn1 = writer.channel("NIDAQ/Dev0/1", 1.0);
    auto chn2 = writer.channel("NIDAQ/Dev0/0", 2.0);
    auto chn3 = writer.channel("NIDAQ/Dev1/2", 0.5);
    auto bseq = writer.bseq();
    auto t50 = writer.time(bseq, writer.constant(50 * us));
    auto t100 = writer.time(bseq, writer.constant(100 * us));
    auto t200 = writer.time(bseq, writer.constant(200 * us));
    writer.output(bseq, 1, t100, 0, writer.constant(3.0), chn1);
    writer.output(bseq, 2, t50, 0, writer.constant(4.0), chn2);
    writer.output(bseq, 3, t200, 0, writer.constant(5.0), chn2);
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);
    expseq->init_run();
    expseq->pre_run();

    auto outputs = get_outputs(expseq.get(), 10);
    REQUIRE(outputs.size() == 3);
    // Each set pulse is a step, all channels end at the time of the last point.
    check_output(outputs[0], "NIDAQ/Dev0/1", {
            {0, 1.0, no_id},
            {100 * us, 1.0, no_id},
            {100 * us, 3.0, 1},
            {200 * us, 3.0, 1},
        });
    check_output(outputs[1], "NIDAQ/Dev0/0", {
            {0, 2.0, no_id},
            {50 * us, 2.0, no_id},
            {50 * us, 4.0, 2},
            {200 * us, 4.0, 2},
            {200 * us, 5.0, 3},
        });
    // Channel without any pulses.
    check_output(outputs[2], "NIDAQ/Dev1/2", {
            {0, 0.5, no_id},
            {200 * us, 0.5, no_id},
        });
    (void)chn3;

    run_seq(expseq.get(), 0);
}

TEST_CASE("ramp") {
    SeqWriter writer;
    auto chn1 = writer.channel("NIDAQ/Dev0/1", 1.0);
    auto chn2 = writer.channel("NIDAQ/Dev0/2", 2.0);
    auto bseq = writer.bseq();
    auto t100 = writer.time(bseq, writer.constant(100 * us));
    auto t150 = writer.time(bseq, writer.constant(150 * us));
    // Ramp from 1 to 2 in 10us
    writer.output(bseq, 1, t100, writer.constant(10 * us),
                  writer.linear_ramp(1, 1e-7), chn1);
    // Set pulse after the ramp
    writer.output(bseq, 2, t150, 0, writer.constant(3.0), chn1);
    // Ramp from 2 to 0 in 20us, ends last
    writer.output(bseq, 3, t150, writer.constant(20 * us),
                  writer.linear_ramp(2, -1e-7), chn2);
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);
    expseq->init_run();
    expseq->pre_run();

    for (int pts_per_ramp: {6, 11}) {
        INFO(pts_per_ramp);
        auto outputs = get_outputs(expseq.get(), pts_per_ramp);
        REQUIRE(outputs.size() == 2);

        std::vector<Point> pts1{{0, 1.0, no_id}, {100 * us, 1.0, no_id}};
        add_linear_ramp(pts1, 100 * us, 10 * us, pts_per_ramp, 1, 1e-7, 1);
        pts1.push_back({150 * us, 2.0, 1});
        pts1.push_back({150 * us, 3.0, 2});
        pts1.push_back({170 * us, 3.0, 2});
        check_output(outputs[0], "NIDAQ/Dev0/1", pts1);

        std::vector<Point> pts2{{0, 2.0, no_id}, {150 * us, 2.0, no_id}};
        add_linear_ramp(pts2, 150 * us, 20 * us, pts_per_ramp, 2, -1e-7, 3);
        check_output(outputs[1], "NIDAQ/Dev0/2", pts2);
    }

    // At least the first and last points are included for each ramp.
    for (int pts_per_ramp: {0, 1, 2}) {
        INFO(pts_per_ramp);
        auto outputs = get_outputs(expseq.get(), pts_per_ramp);
        REQUIRE(outputs.size() == 2);
        check_output(outputs[0], "NIDAQ/Dev0/1", {
                {0, 1.0, no_id},
                {100 * us, 1.0, no_id},
                {100 * us, 1.0, 1},
                {110 * us, 2.0, 1},
                {150 * us, 2.0, 1},
                {150 * us, 3.0, 2},
                {170 * us, 3.0, 2},
            });
        check_output(outputs[1], "NIDAQ/Dev0/2", {
                {0, 2.0, no_id},
                {150 * us, 2.0, no_id},
                {150 * us, 2.0, 3},
                {170 * us, 0.0, 3},
            });
    }

    run_seq(expseq.get(), 0);
}

TEST_CASE("interrupted_ramp") {
    SeqWriter writer;
    auto chn1 = writer.channel("NIDAQ/Dev0/1", 1.0);
    auto bseq = writer.bseq();
    auto t100 = writer.time(bseq, writer.constant(100 * us));
    auto t104 = writer.time(bseq, writer.constant(104 * us));
    auto t200 = writer.time(bseq, writer.constant(200 * us));
    // Ramp from 1 to 2 in 10us, interrupted by a set pulse at 104us.
    writer.output(bseq, 1, t100, writer.constant(10 * us),
                  writer.linear_ramp(1, 1e-7), chn1);
    writer.output(bseq, 2, t104, 0, writer.constant(5.0), chn1);
    // Ramp interrupted by another ramp at 200us.
    writer.output(bseq, 3, t200, writer.constant(10 * us),
                  writer.linear_ramp(-1, 1e-7), chn1);
    writer.output(bseq, 4, t200, writer.constant(20 * us),
                  writer.linear_ramp(3, -1e-7), chn1);
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);
    expseq->init_run();
    expseq->pre_run();

    auto outputs = get_outputs(expseq.get(), 5);
    REQUIRE(outputs.size() == 1);
    std::vector<Point> pts{{0, 1.0, no_id}, {100 * us, 1.0, no_id}};
    // The ramp ends at the time of the next pulse.
    add_linear_ramp(pts, 100 * us, 4 * us, 5, 1, 1e-7, 1);
    pts.push_back({104 * us, 5.0, 2});
    pts.push_back({200 * us, 5.0, 2});
    // The second ramp at the same time overwrites the first one.
    add_linear_ramp(pts, 200 * us, 20 * us, 5, 3, -1e-7, 4);
    check_output(outputs[0], "NIDAQ/Dev0/1", pts);

    run_seq(expseq.get(), 0);
}

TEST_CASE("same_time") {
    SeqWriter writer;
    auto chn1 = writer.channel("NIDAQ/Dev0/1", 1.0);
    auto bseq = writer.bseq();
    auto t100 = writer.time(bseq, writer.constant(100 * us));
    auto t200 = writer.time(bseq, writer.constant(200 * us));
    // The pulse with the larger ID wins.
    writer.output(bseq, 1, t100, 0, writer.constant(3.0), chn1);
    writer.output(bseq, 2, t100, 0, writer.constant(4.0), chn1);
    // The ramp overrides the set pulse.
    writer.output(bseq, 3, t200, 0, writer.constant(6.0), chn1);
    writer.output(bseq, 4, t200, writer.constant(10 * us),
                  writer.linear_ramp(0, 1e-7), chn1);
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);
    expseq->init_run();
    expseq->pre_run();

    auto outputs = get_outputs(expseq.get(), 2);
    REQUIRE(outputs.size() == 1);
    check_output(outputs[0], "NIDAQ/Dev0/1", {
            {0, 1.0, no_id},
            {100 * us, 1.0, no_id},
            {100 * us, 4.0, 2},
            {200 * us, 4.0, 2},
            {200 * us, 0.0, 4},
            {210 * us, 1.0, 4},
        });

    run_seq(expseq.get(), 0);
}

TEST_CASE("conditional") {
    SeqWriter writer;
    auto chn1 = writer.channel("NIDAQ/Dev0/1", 1.0);
    auto chn2 = writer.channel("NIDAQ/Dev0/2", 2.0);
    auto g_cond1 = writer.slot(IR::Type::Bool);
    auto g_cond2 = writer.slot(IR::Type::Bool);
    auto cond1 = writer.global(g_cond1);
    auto cond2 = writer.global(g_cond2);
    auto bseq = writer.bseq();
    auto t100 = writer.time(bseq, writer.constant(100 * us));
    auto t104 = writer.time(bseq, writer.constant(104 * us));
    auto t200 = writer.time(bseq, writer.constant(200 * us));
    // Disabled set pulse
    writer.output(bseq, 1, t100, 0, writer.constant(3.0), chn1, cond1);
    // Ramp interrupted by a conditional pulse
    writer.output(bseq, 2, t100, writer.constant(10 * us),
                  writer.linear_ramp(2, 1e-7), chn2);
    writer.output(bseq, 3, t104, 0, writer.constant(5.0), chn2, cond2);
    // Unconditional pulse to determine the end time
    writer.output(bseq, 4, t200, 0, writer.constant(4.0), chn2);
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);

    for (bool c1: {false, true}) {
        for (bool c2: {false, true}) {
            INFO(c1);
            INFO(c2);
            expseq->init_run();
            expseq->host_seq.set_global(g_cond1, c1);
            expseq->host_seq.set_global(g_cond2, c2);
            expseq->pre_run();

            auto outputs = get_outputs(expseq.get(), 3);
            REQUIRE(outputs.size() == 2);
            if (c1) {
                check_output(outputs[0], "NIDAQ/Dev0/1", {
                        {0, 1.0, no_id},
                        {100 * us, 1.0, no_id},
                        {100 * us, 3.0, 1},
                        {200 * us, 3.0, 1},
                    });
            }
            else {
                check_output(outputs[0], "NIDAQ/Dev0/1", {
                        {0, 1.0, no_id},
                        {200 * us, 1.0, no_id},
                    });
            }
            std::vector<Point> pts2{{0, 2.0, no_id}, {100 * us, 2.0, no_id}};
            if (c2) {
                add_linear_ramp(pts2, 100 * us, 4 * us, 3, 2, 1e-7, 2);
                pts2.push_back({104 * us, 5.0, 3});
                pts2.push_back({200 * us, 5.0, 3});
            }
            else {
                add_linear_ramp(pts2, 100 * us, 10 * us, 3, 2, 1e-7, 2);
                pts2.push_back({200 * us, 3.0, 2});
            }
            pts2.push_back({200 * us, 4.0, 4});
            check_output(outputs[1], "NIDAQ/Dev0/2", pts2);

            run_seq(expseq.get(), 0);
        }
    }
}

TEST_CASE("global_values") {
    SeqWriter writer;
    auto chn1 = writer.channel("NIDAQ/Dev0/1", 1.0);
    auto g_time = writer.slot(IR::Type::Float64);
    auto g_val = writer.slot(IR::Type::Float64);
    auto g_len = writer.slot(IR::Type::Float64);
    auto bseq = writer.bseq();
    auto t1 = writer.time(bseq, writer.global(g_time));
    auto t2 = writer.time(bseq, writer.constant(500 * us));
    writer.output(bseq, 1, t1, 0, writer.global(g_val), chn1);
    writer.output(bseq, 2, t2, writer.global(g_len),
                  writer.linear_ramp(0, 1e-7), chn1);
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);

    struct Param {
        int64_t t;
        double v;
        int64_t len;
    };
    for (auto [t, v, len]: {Param{100 * us, 2.5, 10 * us}, Param{300 * us, -1.5, 30 * us}}) {
        INFO(t);
        expseq->init_run();
        expseq->host_seq.set_global(g_time, double(t));
        expseq->host_seq.set_global(g_val, v);
        expseq->host_seq.set_global(g_len, double(len));
        expseq->pre_run();

        auto outputs = get_outputs(expseq.get(), 3);
        REQUIRE(outputs.size() == 1);
        std::vector<Point> pts{{0, 1.0, no_id}, {t, 1.0, no_id}, {t, v, 1},
                               {500 * us, v, 1}};
        add_linear_ramp(pts, 500 * us, len, 3, 0, 1e-7, 2);
        check_output(outputs[0], "NIDAQ/Dev0/1", pts);

        run_seq(expseq.get(), 0);
    }
}

TEST_CASE("multiple_bseqs") {
    SeqWriter writer;
    auto chn1 = writer.channel("NIDAQ/Dev0/1", 1.0);
    auto chn2 = writer.channel("NIDAQ/Dev0/2", 2.0);
    auto bseq1 = writer.bseq();
    auto bseq2 = writer.bseq();
    writer.default_target(bseq1, bseq2);
    {
        auto t100 = writer.time(bseq1, writer.constant(100 * us));
        writer.output(bseq1, 1, t100, 0, writer.constant(3.0), chn1);
    }
    {
        auto t50 = writer.time(bseq2, writer.constant(50 * us));
        auto t80 = writer.time(bseq2, writer.constant(80 * us));
        writer.output(bseq2, 2, t50, 0, writer.constant(4.0), chn2);
        writer.output(bseq2, 3, t80, writer.constant(10 * us),
                      writer.linear_ramp(5, 1e-7), chn1);
    }
    auto expseq = writer.create_sequence();
    REQUIRE(expseq);
    expseq->init_run();

    expseq->pre_run();
    {
        auto outputs = get_outputs(expseq.get(), 2);
        REQUIRE(outputs.size() == 2);
        check_output(outputs[0], "NIDAQ/Dev0/1", {
                {0, 1.0, no_id},
                {100 * us, 1.0, no_id},
                {100 * us, 3.0, 1},
            });
        check_output(outputs[1], "NIDAQ/Dev0/2", {
                {0, 2.0, no_id},
                {100 * us, 2.0, no_id},
            });
    }
    run_seq(expseq.get(), bseq2);

    // The start values of the second basic sequence are the final values of the first one.
    expseq->pre_run();
    {
        auto outputs = get_outputs(expseq.get(), 2);
        REQUIRE(outputs.size() == 2);
        check_output(outputs[0], "NIDAQ/Dev0/1", {
                {0, 3.0, no_id},
                {80 * us, 3.0, no_id},
                {80 * us, 5.0, 3},
                {90 * us, 6.0, 3},
            });
        check_output(outputs[1], "NIDAQ/Dev0/2", {
                {0, 2.0, no_id},
                {50 * us, 2.0, no_id},
                {50 * us, 4.0, 2},
                {90 * us, 4.0, 2},
            });
    }
    run_seq(expseq.get(), 0);
}
