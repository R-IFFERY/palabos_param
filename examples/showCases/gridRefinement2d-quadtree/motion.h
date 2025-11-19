//
// Created by wk on 2022/7/23.
//

#ifndef MOTION_H
#define MOTION_H

#include <cmath>
#include <utility>
#include <core/array.h>

using namespace plb;
// MODE STARTUP is hard coded.
typedef enum MOTION_MODE { SIN, CONST, LINEAR, extFILE, STARTUP } motionMode;

typedef enum MOTION_TYPE { TR, ROT } motionType;

typedef enum Unit_Sys { PHY, LB } unitSys;

template <typename T>
class Motion {
public:
    Motion() = default;
    Motion(
        motionMode mode_, motionType type_, T ampl_, T offset_ = 0, T period_ = 0, T phase_ = 0,
        unitSys unit_ = PHY) :
        mode(mode_),
        type(type_),
        ampl(ampl_),
        offset(offset_),
        period(period_),
        phase(phase_),
        unit(unit_)
    { }

    Motion(motionMode mode_, motionType type_, std::string filename_);
    void toLB(T dx, T dt);
    void reloadFromFile(); // 新增：重新读取参数文件
    plb::Array<T, 3> getMotion(plint t);

public:
    motionMode mode {};
    motionType type {};
    T ampl, offset, period, phase;
    T dx, dt;
    unitSys unit = PHY;

    std::string filename;
    std::vector<T> ft, fd, fv, fa;

    T getMaxTime() const; // 新增：获取参数文件中的最大时间点
};

template <typename T>
class Wall {
public:
    void readWall();
    void readWallAndRefine(T edgeLengthThreshold);
    void toLB(T dx, T dt);
    void updateState(plint t);

    plb::Array<T, 2> getPosition(plb::Array<T, 2> &pos);

    plb::Array<T, 2> getVelocity(plb::Array<T, 2> &pos);

    plb::Array<T, 2> getAcceleration(plb::Array<T, 2> &pos);

public:
    std::vector<Motion<T>> modes;
    std::string fname;
    // 三个自由度的运动参数文件
    std::vector<std::string> paramFile;
    std::vector<plb::Array<T, 2>> vertices0;
    std::vector<T> lengths;
    plint numVertices {};
    plb::Array<T, 2> mountPoint;

    T disR, velR, accR;
    plb::Array<T, 2> disT, velT, accT;
};

#endif  // MOTION_H
