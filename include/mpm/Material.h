#pragma once
#include<array>
#include"mpm/Particle.h"


namespace MPM {
    class Material {
        public:
            Material(int matType,double density,double young,double poisson,int eosType = 0, double yield0 = 0, double tangMod = 0.0) 
                : MatType(matType), EosType(eosType), Density(density), Young(young), Poisson(poisson), Yield0(yield0), TangMod(tangMod)
            {
            }

            int GetMatType() const{ return MatType; }
            int GetEosType() const{ return EosType; }
            double GetDensity() const{ return Density; }
            double GetYoung() const{ return Young; }
            double GetPoisson() const{ return Poisson; }
            double GetYield0() const{ return Yield0; }

            void M3DM1(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const;                  //弹性

            void M3DM2(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const;       //理想弹塑性        

            void M3DM3(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const;       //各向同性线性硬化弹塑性


            void Constitution(const std::array<double, 6>& dinc,const std::array<double, 3> vort, Particle& pt, double dt, double DCell, double bq1 = 1.5, double bq2 = 0.06) const;


        private:
            int MatType;
            int EosType;
            double Density;
            double Young;
            double Poisson;
            double Yield0 = 0.0;     //初始屈服应力
            double TangMod = 0.0;    //切线模量

            static void sigrot(const std::array<double, 3>& vort, std::array<double, 6>& sig, double& sm, std::array<double, 6>& sd);

            static double bulkq(const Particle& pt, double volumeStrain, double dt, double DCell, double bq1, double bq2);
            
            static void lieupd(Particle& pt, double vol, double volumeStrain, double ieinc, double dt, double DCell, double bq1, double bq2);
    };
}