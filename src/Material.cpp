#include<mpm/Material.h>
#include<array>
#include<stdexcept>
#include<cmath>

namespace MPM {
    void Material::sigrot(const std::array<double, 3>& vort, std::array<double, 6>& sig, double& sm, std::array<double, 6>& sd) {
        const double q1 = 2.0 * sig[5] * vort[2];
        const double q2 = 2.0 * sig[4] * vort[1];
        const double q3 = 2.0 * sig[3] * vort[0];

        std::array<double, 6> rot{};
        rot[0] = -q1 + q2;
        rot[1] = q1 - q3;
        rot[2] = -q2 + q3;
        rot[3] =  vort[0] * (sig[1] - sig[2]) + vort[2] * sig[4] - vort[1] * sig[5];
        rot[4] =  vort[1] * (sig[2] - sig[0]) + vort[0] * sig[5] - vort[2] * sig[3];
        rot[5] =  vort[2] * (sig[0] - sig[1]) + vort[1] * sig[3] - vort[0] * sig[4];

        for (int i = 0; i < 6; ++i) {
            sig[i] += rot[i];
        }

        sm = (sig[0] + sig[1] + sig[2]) / 3.0;
        sd = sig;

        for (int i = 0; i < 3; ++i) {
            sd[i] -= sm;
        }
    }

    double Material::bulkq(const Particle& pt, double volumeStrain, double dt, double DCell, double bq1, double bq2) {
        const double d = std::min(volumeStrain / dt, 0.0);

        return (bq1 * DCell * DCell * d * d - bq2 * DCell * pt.cp * d) * pt.mass / pt.VOL;
    }       //算粒子的q


    void Material::lieupd(Particle& pt, double vol, double volumeStrain, double ieinc, double dt, double DCell, double bq1, double bq2) {
        pt.q = 0.0;
        if(pt.sm < 0) pt.q = bulkq(pt, volumeStrain, dt, DCell, bq1,  bq2);

        ieinc -= pt.q * volumeStrain * 2.0;
        pt.ie += 0.5 * ieinc * 0.5 * (vol + pt.VOL);     //更新内能
    }



    void Material::M3DM1(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const{
        ieinc = 0.0;
        for(int i = 0;i < 6;++i) {
            ieinc += sig[i] * dinc[i];
        }  //功

        const double G2 = Young / (1.0 + Poisson);
        const double G = 0.5 * G2;
        const double K3 = Young / (1.0 - 2.0 * Poisson);

        const double dem = (dinc[1] + dinc[2] + dinc[0]) / 3.0;

        pt.sd[0] += G2 * (dinc[0] - dem);
        pt.sd[1] += G2 * (dinc[1] - dem);
        pt.sd[2] += G2 * (dinc[2] - dem);
        pt.sd[3] += G * dinc[3];
        pt.sd[4] += G * dinc[4];
        pt.sd[5] += G * dinc[5];

        pt.sm += K3 * dem;
        //更新应力

        const auto& sd = pt.sd;

        const double J2 = 0.5 * (sd[0] * sd[0] + sd[1] * sd[1] + sd[2] * sd[2]) + sd[3] *sd[3] + sd[4] * sd[4] + sd[5] * sd[5];
        pt.Seqv = sqrt(3.0 * J2);
        // vM等效应力

        for (int i = 0; i < 6; ++i) {
            if(i < 3) ieinc += (sd[i] + pt.sm) * dinc[i];
            else ieinc += sd[i] * dinc[i];
        }
    }            
    
    void Material::M3DM2(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const{
        if (!std::isfinite(Yield0) || Yield0 <= 0.0) {
            throw std::invalid_argument("MatType 2 requires a positive Yield0");
        }

        M3DM1(sig, dinc, pt, ieinc);

        const double trialseqv = pt.Seqv;
        if(trialseqv <= Yield0) return ;
        pt.Seqv = Yield0;

        const double G2 = Young / (1.0 + Poisson);
        const double G = 0.5 * G2;

        pt.epeff += (trialseqv - Yield0) / (3.0 * G);

        for (int i = 0; i < 6; ++i) {
            ieinc -= pt.sd[i] * dinc[i];
            pt.sd[i] = pt.sd[i] * Yield0 / trialseqv;
            ieinc += pt.sd[i] * dinc[i];
        }
    }         


    void Material::M3DM3(const std::array<double, 6>& sig,const std::array<double, 6>& dinc, Particle& pt, double& ieinc) const{
        if (!std::isfinite(TangMod) || TangMod < 0.0 || TangMod >= Young) {
            throw std::invalid_argument("MatType 3 requires 0 <= TangMod < Young");
        }

        if (!std::isfinite(pt.sig_y) || pt.sig_y <= 0.0) {
            throw std::invalid_argument("MatType 3 requires initialized particle yield stress");
        }

        M3DM1(sig, dinc, pt, ieinc);

        const double trialseqv = pt.Seqv;
        if(trialseqv <= pt.sig_y) return ;

        const double G = 0.5 * Young / (1.0 + Poisson);
        const double PlaMod = Young * TangMod / (Young - TangMod);

        pt.epeff += (trialseqv - pt.sig_y) / (3.0 * G + PlaMod);
        pt.sig_y += PlaMod * (trialseqv - pt.sig_y) / (3.0 * G + PlaMod);
        pt.Seqv = pt.sig_y;


        for (int i = 0; i < 6; ++i) {
            ieinc -= pt.sd[i] * dinc[i];
            pt.sd[i] = pt.sd[i] * pt.sig_y / trialseqv;
            ieinc += pt.sd[i] * dinc[i];
        }
    }        
    
    void Material::Constitution(const std::array<double, 6>& dinc, const std::array<double, 3> vort, Particle& pt, double dt, double DCell, double bq1, double bq2) const {
        auto sig = pt.sd;

        for(int i = 0 ; i < 3; ++i) sig[i] += pt.sm;

        sigrot(vort, sig, pt.sm, pt.sd);

        double ieinc = 0.0;

        switch (MatType) {
            case 1:
                M3DM1(sig, dinc, pt, ieinc);      //弹性
                break;

            case 2:
                M3DM2(sig, dinc, pt, ieinc);      //理想弹塑性
                break;

            case 3:
                M3DM3(sig, dinc, pt, ieinc);      //各项线性硬化弹塑性    
                break;
                
            default:
                throw std::invalid_argument("Material type not implemented");
        }

        const double vol = pt.VOL;
        const double volumeStrain = dinc[0] + dinc[1] + dinc[2];

        pt.VOL = vol * (1.0 + dinc[0] + dinc[1] + dinc[2]);   //更新体积
        lieupd(pt, vol, volumeStrain, ieinc, dt, DCell, bq1, bq2);     //更新内能
    }

    
}