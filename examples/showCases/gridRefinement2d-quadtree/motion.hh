//
// Created by wk on 2022/7/24.
//

#ifndef MOTION_HH
#define MOTION_HH

#include <cmath>
#include <core/array.h>
#include <io/parallelIO.h>
#include <sstream>
#include <filesystem>
#include <thread>
#include <chrono>
namespace fs = std::filesystem;

#include "motion.h"
using namespace plb;
template <typename T>
Motion<T>::Motion(motionMode mode_, motionType type_, std::string filename_) :
    mode(mode_), type(type_), filename(std::move(filename_))
{
    std::ifstream fmode(filename.c_str());
    if (!fmode.is_open()) {
        plb::pcerr << "Unable to open mode file" << std::endl;
    }
    std::string s;
    while (fmode.good()) {
        fmode >> s;
        ft.push_back(std::stod(s));
        fmode >> s;
        fd.push_back(std::stod(s));
        fmode >> s;
        fv.push_back(std::stod(s));
        fmode >> s;
        fa.push_back(std::stod(s));
    }
}
template <typename T>
void Motion<T>::reloadFromFile() {
    // 清空原有数据
    ft.clear();
    fd.clear();
    fv.clear();
    fa.clear();
    // 重新读取文件
    std::ifstream fmode(filename.c_str());
    if (!fmode.is_open()) {
        plb::pcerr << "Unable to open mode file: " << filename << std::endl;
        return;
    }
    std::string s;
    while (fmode.good()) {
        fmode >> s; ft.push_back(std::stod(s));
        fmode >> s; fd.push_back(std::stod(s));
        fmode >> s; fv.push_back(std::stod(s));
        fmode >> s; fa.push_back(std::stod(s));
    }
    // toLB(dx, dt); // 重新转换为LB单位
    unit = PHY; // 重置单位状态，确保下一次调用toLB时进行转换

    pcout << "*********************** extFILE mode ****************************************" << std::endl;

    for (size_t i = 0; i < ft.size(); i++) {
        ft[i] /= dt; // 时间转换通用

        if (type == TR) { // 平移运动
            fd[i] /= dx;          // 位移：物理长度→格子数
            fv[i] = fv[i] * dt / dx; // 速度：米/秒 → 格子/步
            fa[i] = fa[i] * dt*dt / dx; // 加速度：米/秒² → 格子/步²
        } else { // 旋转运动
            // 角度不转换
            fv[i] = fv[i] * dt; // 角速度：rad/s → rad/步
            fa[i] = fa[i] * dt*dt; // 角加速度：rad/s² → rad/步²
            pcout << "角度不转换" << std::endl;
        }
    }
    for (size_t i = 0; i < ft.size(); i++) {
        pcout << "Converted: ft=" << ft[i] << ", fd=" << fd[i]
              << ", fv=" << fv[i] << ", fa=" << fa[i] << std::endl;
    }
}

template <typename T>
T Motion<T>::getMaxTime() const {
    if (ft.empty()) return 0;
    return ft.back();  // 返回最后一个时间点
}

template <typename T>
void Motion<T>::toLB(T dx_, T dt_)
{
    dx = dx_;
    dt = dt_;
    if (unit == LB) {
        return;
    }

    period /= dt;

    if (type == TR) {
        ampl /= dx;
        offset /= dx;
    }
    // 核心：转换extFILE模式的物理数据为LB单位（直接覆盖原数组）
    if (mode == extFILE) {
        pcout << "*********************** extFILE mode ****************************************" << std::endl;

        for (size_t i = 0; i < ft.size(); i++) {
            ft[i] /= dt; // 时间转换通用

            if (type == TR) { // 平移运动
                fd[i] /= dx;          // 位移：物理长度→格子数
                fv[i] = fv[i] * dt / dx; // 速度：米/秒 → 格子/步
                fa[i] = fa[i] * dt*dt / dx; // 加速度：米/秒² → 格子/步²
            } else { // 旋转运动
                // 角度不转换
                fv[i] = fv[i] * dt; // 角速度：rad/s → rad/步
                fa[i] = fa[i] * dt*dt; // 角加速度：rad/s² → rad/步²
                pcout << "角度不转换" << std::endl;
            }
        }
        for (size_t i = 0; i < ft.size(); i++) {
            pcout << "Converted: ft=" << ft[i] << ", fd=" << fd[i]
                  << ", fv=" << fv[i] << ", fa=" << fa[i] << std::endl;
        }
    }
    unit = LB;
}

template <typename T>
plb::Array<T, 3> Motion<T>::getMotion(plint t)
{
    switch (mode) {
    case SIN: {
        double pi = std::acos((double)-1);
        T omega = 1.0 / period * 2.0 * pi;
        T dis = ampl * cos(omega * t + phase) + offset;
        T vel = -ampl * omega * sin(omega * t + phase);
        T acc = -ampl * omega * omega * cos(omega * t + phase);
        return plb::Array<T, 3>(dis, vel, acc);
    }
    case CONST: {
        return plb::Array<T, 3>(offset, 0, 0);
    }
    case LINEAR: {
        return plb::Array<T, 3>(ampl * t + offset, ampl, 0);
    }
    case extFILE: {

        if (ft.empty()) {
            // 没有读到数据文件，返回 0,输出警告
            plb::pcout << "=================================" << std::endl;
            plb::pcout << "No data read from file " << filename << std::endl;
            plb::pcout << "=================================" << std::endl;
            return plb::Array<T, 3>(0, 0, 0);
        }

        // toLB(dx, dt); // 确保数据为LB单位

        T tLB = t;
        auto it = std::lower_bound(ft.begin(), ft.end(), tLB);
        if (it == ft.begin()) {
            // 时间早于第一个点，直接取第一个
            size_t i = 0;
            return plb::Array<T, 3>(fd[i] + offset, fv[i], fa[i]);
        } else if (it == ft.end()) {
            // 时间超过最后一个点，取最后一个
            size_t i = ft.size() - 1;
            return plb::Array<T, 3>(fd[i] + offset, fv[i], fa[i]);
        } else {
            // 在 [i-1, i] 区间内做线性插值
            size_t i = it - ft.begin();
            size_t i0 = i - 1;
            size_t i1 = i;
            T t0 = ft[i0], t1 = ft[i1];
            T delta_ft = ft[i1] - ft[i0];
            T w = (tLB - t0) / delta_ft;
            T dis = (1 - w) * fd[i0] + w * fd[i1];
            T vel = (1 - w) * fv[i0] + w * fv[i1];
            T acc = (1 - w) * fa[i0] + w * fa[i1];
            return plb::Array<T, 3>(dis + offset, vel, acc);
        }
    }

    case STARTUP: {
        double pi = std::acos((double)-1);
        T alpha0 {pi / 4}, alphas {11.5}, t1 {1.}, t2 {2.}, maxG {23.};
        T tPhy = t * dt;
        T k = alpha0 / maxG;
        T dis = std::log(std::cosh(alphas * (tPhy - t1)) / std::cosh(alphas * (tPhy - t2)))
                - alphas * (t1 - t2);
        dis *= k;
        T vel = (cosh(alphas * (tPhy - t2))
                 * ((alphas * sinh(alphas * (tPhy - t1))) / cosh(alphas * (tPhy - t2))
                    - (alphas * cosh(alphas * (tPhy - t1)) * sinh(alphas * (tPhy - t2)))
                          / pow(cosh(alphas * (tPhy - t2)), 2)))
                / cosh(alphas * (tPhy - t1));
        vel *= k;
        vel *= dt;
        T acc = 0;  // dump variable
        return plb::Array<T, 3>(dis, vel, acc);
    }
    default:
        return plb::Array<T, 3>(0, 0, 0);
    }
}

// Wall
template <typename T>
void Wall<T>::readWall()
{
    std::ifstream ifile(fname.c_str());
    plb::Array<T, 2> ibdot1, ibdot2;
    T tmp;
    ifile >> ibdot1[0] >> ibdot1[1];
    while (ifile.good()) {
        ifile >> ibdot2[0] >> ibdot2[1];
        vertices0.push_back((ibdot1 + ibdot2) / 2.0);
        tmp = sqrt(pow((ibdot2[0] - ibdot1[0]), 2) + pow((ibdot2[1] - ibdot1[1]), 2));
        lengths.push_back(tmp);
        std::swap(ibdot1, ibdot2);
    }
    numVertices = (plint)vertices0.size();
}

template <typename T>
void Wall<T>::readWallAndRefine(T edgeLengthThreshold)
{
    std::ifstream ifile(fname.c_str());
    plb::Array<T, 2> ibdot1, ibdot2, interval, tmpDot;
    T len;
    pluint sectionNum;
    ifile >> ibdot1[0] >> ibdot1[1];
    while (ifile.good()) {
        ifile >> ibdot2[0] >> ibdot2[1];
        interval = ibdot2 - ibdot1;
        len = sqrt(pow(interval[0], 2) + pow(interval[1], 2));
        sectionNum = 1;
        while (len > edgeLengthThreshold) {
            len /= 2;
            interval/=2;
            sectionNum*=2;
        }
        tmpDot = ibdot1 + interval / 2.;
        for (pluint i = 0; i < sectionNum; ++i) {
            vertices0.push_back(tmpDot);
            lengths.push_back(len);
            tmpDot += interval;
        }
        std::swap(ibdot1, ibdot2);
    }
    numVertices = (plint)vertices0.size();
}

template <typename T>
void Wall<T>::toLB(T dx, T dt)
{
    for (auto &ver : vertices0) {
        ver /= dx;
    }

    for (auto &len : lengths) {
        len /= dx;
    }

    for (unsigned int i = 0; i < modes.size(); i++) {
        modes[i].toLB(dx, dt);
    }
}

template <typename T>
void Wall<T>::updateState(plint t)
{
    plb::Array<T, 3> tmp;
    // Rotation
    tmp = modes[0].getMotion(t);
    disR = tmp[0];
    velR = tmp[1];
    accR = tmp[2];

    // Translation
    for (int i = 0; i < 2; i++) {
        tmp = modes[i + 1].getMotion(t);
        disT[i] = tmp[0];
        velT[i] = tmp[1];
        accT[i] = tmp[2];
    }
}

template <typename T>
plb::Array<T, 2> Wall<T>::getPosition(plb::Array<T, 2> &pos)
{
    plb::Array<T, 2> dis;
    dis[0] = cos(disR) * pos[0] - sin(disR) * pos[1];
    dis[1] = sin(disR) * pos[0] + cos(disR) * pos[1];
    dis += disT;
    return dis;
}
template <typename T>
plb::Array<T, 2> Wall<T>::getVelocity(plb::Array<T, 2> &pos)
{
    plb::Array<T, 2> rp, vel;
    rp = pos - disT;
    vel[0] = -velR * rp[1];
    vel[1] = velR * rp[0];
    vel += velT;
    return vel;
}
template <typename T>
plb::Array<T, 2> Wall<T>::getAcceleration(plb::Array<T, 2> &pos)
{
    plb::Array<T, 2> rp, acc;
    rp = pos - disT;
    acc[0] = -accR * rp[1];
    acc[1] = accR * rp[0];
    acc += accT;
    return acc;
}

#endif  // MOTION_HH
