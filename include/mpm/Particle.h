#pragma once
#include<array>


namespace MPM {
    struct Particle {
        std::array<double, 3> Xp{};
        std::array<double, 3> VXp{};
        std::array<double, 3> FXp{}; 
        std::array<double, 3> Xx{};

        double mass = 0.0;
        double VOL = 0.0;     
        double q = 0.0;           // 人工体积黏性    

        std::array<double, 6> sd{};    //偏应力
        double sm = 0.0;     // 平均正应力
        double Seqv = 0.0;  //等效应力
        double ie = 0.0;    //内能
        double epeff = 0.0;  // 累计等效塑性应变
        double cp = 0.0;   //声速
        double sig_y = 0.0;   //硬化后屈服应力
    };

    struct Body {
        int mat = 0;        
        int par_begin = 0;  
        int par_end = 0;   
        std::array<double, 3> Gravp{};      //重力加速度
    };
}