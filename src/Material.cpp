#include <algorithm>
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

    void Material::hieupd(const std::array<double, 6>& dinc, const std::array<double, 6>& sold, Particle& pt, double vold, double smold, bool failure, double& ieinc) {
        const double dvol = 0.5 * (pt.VOL - vold);

        ieinc = dvol * (smold - 2.0 * pt.q);

        if(!failure) {
            double devW = 0.0;

            for(int i = 0; i < 6;++i) devW += dinc[i] * (sold[i] + pt.sd[i]);

            ieinc += 0.25 * devW * (pt.VOL + vold);
        }

        pt.ie += ieinc;
    }


    double Material::ElasticWaveSpeed() const {
        return std::sqrt(Young * (1.0 - Poisson) / ((1.0 + Poisson) * (1.0 - 2.0 * Poisson) * Density));
    }

    void Material::eos1(const std::array<double, 6>& dinc, const std::array<double, 6>& sold, Particle& pt, double vold, double smold, bool failure, double& ieinc) const {
        const double vol0 = pt.mass / Density;
        const double den = pt.mass / pt.VOL;
        const double mu = den / Density - 1.0;
        const double dvol = pt.VOL - vold;

        const double A = cEos[0] + mu * (cEos[1] + mu * (cEos[2] + mu * cEos[3]));
        const double B = cEos[4] + mu * (cEos[5] + mu * cEos[6]);

        hieupd(dinc, sold, pt, vold, smold, failure, ieinc);

        double pnew = (A + (B * pt.ie / vol0)) / (1.0 + 0.5 * B * dvol / vol0);

        if(failure && pnew < 0) pnew = 0;
        
        ieinc -= 0.5 * pnew * dvol;
        pt.ie -= 0.5 * pnew * dvol;

        pt.sm = -pnew;
    }


    void Material::eos2(const std::array<double, 6>& dinc, const std::array<double, 6>& sold,
                        Particle& pt, double vold, double smold, bool failure, double& ieinc,
                        double dt, double DCell, double bq1, double bq2) const {
        const double c0 = cEos[0];
        const double slope = cEos[1];
        const double gamma0 = cEos[2];
        const double gammaSlope = cEos[3];
        if (!(pt.VOL > 0.0 && pt.mass > 0.0 && Density > 0.0 && c0 > 0.0)) {
            throw std::domain_error("EOS 2 requires positive volume, mass, density and sound speed");
        }

        const double vol0 = pt.mass / Density;
        const double mu = vol0 / pt.VOL - 1.0;
        const double bulk = Density * c0 * c0;
        const double energyCoeff = gamma0 + gammaSlope * mu;
        double coldPressure = bulk * mu;
        double coldDerivative = bulk;
        if (mu > 0.0) {
            const double denominator = 1.0 - (slope - 1.0) * mu;
            if (!(denominator > 0.0)) {
                throw std::domain_error("EOS 2 compression exceeds the Hugoniot limit");
            }
            const double numerator = mu * (1.0 + (1.0 - 0.5 * gamma0) * mu
                                            - 0.5 * gammaSlope * mu * mu);
            const double numeratorDerivative =
                1.0 + (2.0 - gamma0) * mu - 1.5 * gammaSlope * mu * mu;
            coldPressure = bulk * numerator / (denominator * denominator);
            coldDerivative = bulk * numeratorDerivative / (denominator * denominator)
                           + 2.0 * (slope - 1.0) * coldPressure / denominator;
        }

        const double halfVolumeChange = 0.5 * (pt.VOL - vold);
        const double energyDenominator = 1.0 + energyCoeff * halfVolumeChange / vol0;
        if (!(energyDenominator > 0.0)) {
            throw std::domain_error("EOS 2 pressure-energy update is singular");
        }

        if (smold < 0.0) pt.q = bulkq(pt, dinc[0] + dinc[1] + dinc[2], dt, DCell, bq1, bq2);
        hieupd(dinc, sold, pt, vold, smold, failure, ieinc);
        double pressure = (coldPressure + energyCoeff * pt.ie / vol0) / energyDenominator;
        if (failure && pressure < 0.0) pressure = 0.0;
        const double pressureWork = -pressure * halfVolumeChange;
        pt.ie += pressureWork;
        ieinc += pressureWork;
        pt.sm = -pressure;

        const double densityRatio = 1.0 + mu;
        const double soundSquared = (coldDerivative + gammaSlope * pt.ie / vol0
                                   + energyCoeff * pressure / (densityRatio * densityRatio)) / Density;
        const double shearContribution = MatType == 9 ? 0.0 :
            2.0 * Young / (3.0 * (1.0 + Poisson) * Density * densityRatio);
        pt.cp = std::sqrt(std::max(c0 * c0, soundSquared + shearContribution));
    }

    double Material::WaveSpeed() const{
        switch (MatType){
        case 1:
        case 2:
        case 3:
        case 5:
            return ElasticWaveSpeed();
            break;
        
        case 9:
            if (!std::isfinite(Density) || Density <= 0.0 || !std::isfinite(BulkModulus) || BulkModulus <= 0.0) {
                throw std::invalid_argument("Null material requires positive finite density and bulk modulus");
            }
            return std::sqrt(BulkModulus / Density);
            break;
        
        default:
            throw std::invalid_argument("Material type not implemented");
        }
    }

    void Material::seleos(const std::array<double, 6>& dinc, const std::array<double, 6>& sold, Particle& pt, double vold, double smold, bool failure, double& ieinc, double dt, double dCell, double bq1, double bq2) const{
        switch (EosType) {
        case 1:
            eos1(dinc, sold, pt, vold, smold, failure, ieinc);
            break;
        
        case 2:
            eos2(dinc, sold, pt, vold, smold, failure, ieinc, dt, dCell, bq1, bq2);
            break;
        default:
            throw std::invalid_argument("Equation of state type not implemented");
        }
    }

     void Material::elastic_devi(const std::array<double, 6>& dinc, Particle& pt) const {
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

    void Material::M3DM5(const std::array<double, 6>& dinc, Particle& pt, double dt) const {
        const double G = 0.5 * Young / (1.0 + Poisson);
        const double PlaMod = B_jc * n_jc * std::pow(pt.epeff + 0.0001, n_jc - 1.0);

        elastic_devi(dinc, pt);

        const auto& sd = pt.sd;

        const double J2 = 0.5 * (sd[0] * sd[0] + sd[1] * sd[1] + sd[2] * sd[2]) + sd[3] *sd[3] + sd[4] * sd[4] + sd[5] * sd[5];
        pt.Seqv = sqrt(3.0 * J2);
        if(pt.Seqv <= pt.sig_y) return ;

        double depeff = (pt.Seqv - pt.sig_y) / (3.0 * G + PlaMod);
        double newepeff = pt.epeff + depeff;

        double r = std::max(0.001, depeff / (epso * dt));
        
        pt.sig_y = (Yield0 + B_jc * std::pow(newepeff, n_jc)) * (1.0 + C_jc * std::log(r));

        if(pt.Seqv < pt.sig_y) return ;

        pt.epeff = newepeff;

        for(int i = 0; i < 6; ++i) pt.sd[i] *= pt.sig_y / pt.Seqv;

        pt.Seqv = pt.sig_y;
    }
    
    void Material::M3DM7(const std::array<double, 6>& dinc, Particle& pt, double dt) const{
        if (!std::isfinite(dt) || dt <= 0.0) {
            throw std::invalid_argument("M3DM7 requires a positive finite dt");
        }

        if (!std::isfinite(miu) || miu < 0.0) {
            throw std::invalid_argument("M3DM7 requires nonnegative finite viscosity");
        }

        const double tri = (dinc[1] + dinc[2] + dinc[0]) / dt;

        pt.sd[0] = 2 * miu * (dinc[0] / dt - tri / 3.0) ;
        pt.sd[1] = 2 * miu * (dinc[1] / dt - tri / 3.0) ;
        pt.sd[2] = 2 * miu * (dinc[2] / dt - tri / 3.0) ;

        pt.sd[3] = miu * dinc[3] / dt;
        pt.sd[4] = miu * dinc[4] / dt;
        pt.sd[5] = miu * dinc[5] / dt;
    }
    
    void Material::Constitution(const std::array<double, 6>& dinc, const std::array<double, 3> vort, Particle& pt, double dt, double DCell, double bq1, double bq2) const {
        auto sig = pt.sd;
        const auto sold = pt.sd;
        const auto smold = pt.sm;
        const double vold = pt.VOL;

        for(int i = 0 ; i < 3; ++i) sig[i] += pt.sm;

        if(MatType != 9) sigrot(vort, sig, pt.sm, pt.sd);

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

            case 5:
                M3DM5(dinc, pt, dt);          //简化JC     
                break;

            case 9:
                M3DM7(dinc, pt, dt);    //空材料模型
                break;
                
            default:
                throw std::invalid_argument("Material type not implemented");
        }

        const double vol = pt.VOL;
        const double volumeStrain = dinc[0] + dinc[1] + dinc[2];

        pt.VOL = vol * (1.0 + dinc[0] + dinc[1] + dinc[2]);   //更新体积

        if(MatType==5 || MatType == 9) {
            pt.q = 0.0;
            seleos(dinc, sold, pt, vold, smold, false, ieinc, dt, DCell, bq1, bq2);      //状态方程
        }
        else lieupd(pt, vol, volumeStrain, ieinc, dt, DCell, bq1, bq2);     //更新内能
    }
}