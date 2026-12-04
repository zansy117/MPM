#pragma once
#include<array>
#include"mpm/Particle.h"


namespace MPM {
    class Material {
        public:
            Material(int matType,double density,double young,double poisson,int eosType = 0, double yield0 = 0, double tangMod = 0.0,  const std::array<double, 10>& eosConstants = {}, double MIU = 0.0, double bulkModulus = 0.0,double Bjc = 0.0,double njc = 1.0,double Cjc = 0.0,double referenceStrainRate = 1.0) 
                : MatType(matType), EosType(eosType), Density(density), Young(young), Poisson(poisson), Yield0(yield0), TangMod(tangMod), cEos(eosConstants), miu(MIU), BulkModulus(bulkModulus), B_jc(Bjc), n_jc(njc), C_jc(Cjc), epso(referenceStrainRate)
            {
            }

            int GetMatType() const{ return MatType; }
            int GetEosType() const{ return EosType; }
            double GetDensity() const{ return Density; }
            double GetYoung() const{ return Young; }
            double GetPoisson() const{ return Poisson; }
            double GetYield0() const{ return Yield0; }

            double ElasticWaveSpeed() const;
            double WaveSpeed() const;

            void seleos(const std::array<double, 6>& dinc, const std::array<double, 6>& sold, Particle& pt, double vold, double smold, bool failure, double& ieinc, double dt = 1.0, double dCell = 0.0, double bq1 = 1.5, double bq2 = 0.06) const;

            void M3DM1(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const;                  //弹性

            void M3DM2(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const;       //理想弹塑性        

            void M3DM3(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const;       //各向同性线性硬化弹塑性

            void M3DM5(const std::array<double, 6>& dinc, Particle& pt, double dt) const;       //简化JC

            void M3DM7(const std::array<double, 6>& dinc, Particle& pt, double dt) const;    //null材料


            void Constitution(const std::array<double, 6>& dinc,const std::array<double, 3> vort, Particle& pt, double dt, double DCell, double bq1 = 1.5, double bq2 = 0.06) const;


        private:
            int MatType;
            int EosType;
            double Density;
            double Young;
            double Poisson;
            double Yield0 = 0.0;     //初始屈服应力
            double TangMod = 0.0;    //切线模量
            double miu = 0.0;        //动力黏度
            std::array<double, 10> cEos{};  //状态方程常数
            double BulkModulus = 0.0;   //体积模量
            double B_jc = 0.0;  // 硬化系数
            double n_jc = 1.0;  // 硬化指数
            double C_jc = 0.0;  // 应变率敏感系数
            double epso = 1.0;  // 参考塑性应变率

            static void sigrot(const std::array<double, 3>& vort, std::array<double, 6>& sig, double& sm, std::array<double, 6>& sd);

            static double bulkq(const Particle& pt, double volumeStrain, double dt, double DCell, double bq1, double bq2);
            
            static void lieupd(Particle& pt, double vol, double volumeStrain, double ieinc, double dt, double DCell, double bq1, double bq2);

            static void hieupd( const std::array<double, 6>& dinc, const std::array<double, 6>& sold, Particle& pt, double vold, double smold, bool failure, double& ieinc);

            void eos1(const std::array<double, 6>& dinc, const std::array<double, 6>& sold, Particle& pt, double vold, double smold, bool failure, double& ieinc) const;    //多项式状态方程

            void eos2(const std::array<double, 6>& dinc, const std::array<double, 6>& sold, Particle& pt, double vold, double smold, bool failure, double& ieinc, double dt, double DCell, double bq1, double bq2) const;    //Mie–Grüneisen 状态方程

            void elastic_devi(const std::array<double, 6>& dinc, Particle& pt) const;    //弹性情况下的偏应力增量
    };
}