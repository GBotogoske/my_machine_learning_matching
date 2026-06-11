#ifndef MY_UTILSS_HH
#define MY_UTILSS_HH

#include <vector>
#include "Rtypes.h"

class QPoint
{
    public:
        QPoint()
        {
        }
        QPoint(double x0,double y0,double z0, double q0, double dirx0,double diry0,double dirz0, double pitch0 = 0.0, double APA0=-1,double e0=-1)
        {
            x=x0;
            y=y0;
            z=z0;
            q=q0;
            pitch=pitch0;
            APA=APA0;
            dirx=dirx0;
            diry=diry0;
            dirz=dirz0;
            e=e0;
            Efield=0.0;
        }
        virtual ~QPoint() = default;
        double x,y,z,q,pitch,APA,dirx,diry,dirz,e,Efield;
        ClassDef(QPoint, 1);
};

class QCluster : public std::vector<QPoint>
{
    public:
        int objID = -1;
        int type = 0; // 0 --> track, 1-->shower, 2-->PFP, 3-->Slice
        int APA = 0;

        double Length = 0.0;
        double Charge=0.0;
        double Energy=0.0;

        QCluster() = default;
        virtual ~QCluster() = default;

        QCluster(const QCluster& other)
            : std::vector<QPoint>(other), objID(other.objID), type(other.type),APA(other.APA), Length(other.Length), Charge(other.Charge), Energy(other.Energy)
        {}

        QCluster& operator=(const QCluster& other)
        {
            if (this != &other)
            {
                std::vector<QPoint>::operator=(other);
                objID = other.objID;
                type = other.type;
                APA = other.APA;
                Length = other.Length;
                Charge = other.Charge;
                Energy = other.Energy;
            }
            return *this;
        }

        double TotalCharge() const
        {
            double qT = 0.0;
            for (const auto& p : *this) 
            {
                double qi = p.q;
                if (p.pitch > 0.0) qi *= p.pitch;
                qT += qi;
            }
            return qT;
        }
        double calcLength() const
        {
            double L=0.0;
            for (const auto& p : *this) 
            {
                double li = p.pitch;
                L += li;
            }
            return L;
        }
        double TotalEnergy() const
        {
            double eT = 0.0;
            for (const auto& p : *this) 
            {
                double ei = p.e;
                if (p.pitch > 0.0) ei *= p.pitch;
                eT += ei;
            }
            return eT;
        }
        ClassDef(QCluster, 1);
};


class QFlash
{
public:
    QFlash() = default;
    QFlash(const QFlash& qflash) = default;
    virtual ~QFlash() = default;

    int flashID = -1;
    std::vector<double> PE_CH;

    double y = 0.0, z = 0.0, x=0.0, y_err = 0.0, z_err = 0.0;
    double time = 0.0, time_err = 0.0;
    int NCh_active=0;
    double Light=0.0;

    void norm_this_flash()
    {
        if (PE_CH.empty()) return;
        double sum = 0.0;
        for (size_t i = 0; i < PE_CH.size(); ++i) sum += PE_CH[i];
        if (sum <= 0.0) return;
        for (double& v : PE_CH) v /= sum;
    }

    double TotalLight()
    {
        double qT = 0.0;
        for(const auto l: PE_CH)
        {
            qT+=l;
        }
        return qT;
    }
    ClassDef(QFlash, 1);
};

#endif