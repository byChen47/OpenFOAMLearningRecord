#ifndef sloshingSurgeEnergy_H
#define sloshingSurgeEnergy_H
#include "fvMeshFunctionObject.H"
#include "OFstream.H"
#include "scalarField.H"
#include "volFields.H"
#include "wordList.H"

namespace Foam
{
namespace functionObjects
{
class sloshingSurgeEnergy : public fvMeshFunctionObject
{
    scalar rhoL_, nuL_, rhoA_, nuA_, sigma_, beta_;
    scalar Ax_, omega_, phase_, shift_;
    wordList zones_;
    autoPtr<volVectorField> Urel_;
    bool writeDensityFields_;
    void updateRelative(const volVectorField& U, scalar vb);
    fileName outDir_;
    autoPtr<OFstream> stream_;
    List<scalarField> prev_, integral_;
    scalar prevTime_;
    bool havePrev_;

public:
    TypeName("sloshingSurgeEnergy");
    sloshingSurgeEnergy(const word&, const Time&, const dictionary&);
    sloshingSurgeEnergy(const sloshingSurgeEnergy&) = delete;
    void operator=(const sloshingSurgeEnergy&) = delete;
    virtual bool read(const dictionary&);
    virtual bool execute();
    virtual bool write() { return true; }
    virtual bool end() { return true; }
};
}
}
#endif
