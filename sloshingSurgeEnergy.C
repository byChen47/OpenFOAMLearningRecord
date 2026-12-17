#include "sloshingSurgeEnergy.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "fvc.H"
#include "IFstream.H"
#include "uniformDimensionedFields.H"
#include "cellZoneMesh.H"
#include "PstreamReduceOps.H"
#include "OSspecific.H"
#include "IOmanip.H"

namespace Foam
{
namespace functionObjects
{
defineTypeNameAndDebug(sloshingSurgeEnergy, 0);
addToRunTimeSelectionTable(functionObject, sloshingSurgeEnergy, dictionary);
}
}

Foam::functionObjects::sloshingSurgeEnergy::sloshingSurgeEnergy
(
    const word& name, const Time& runTime, const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    rhoL_(1000), nuL_(1.09e-6), rhoA_(1), nuA_(1.48e-5),
    sigma_(0.07), beta_(0.09), Ax_(0), omega_(0), phase_(0), shift_(0),
    zones_(), Urel_(nullptr), writeDensityFields_(true), outDir_(), stream_(nullptr), prev_(), integral_(),
    prevTime_(0), havePrev_(false)
{
    outDir_ = runTime.globalPath()/"postProcessing"/name/runTime.timeName();
    read(dict);
}

bool Foam::functionObjects::sloshingSurgeEnergy::read(const dictionary& dict)
{
    // Start a new object/run for changed parameters. Do not silently reset integrals.
    if (havePrev_)
    {
        WarningInFunction << "Runtime reread ignored after sampling started; "
            << "restart with a new output directory for changed parameters." << nl;
        return true;
    }
    fvMeshFunctionObject::read(dict);
    rhoL_ = dict.lookupOrDefault<scalar>("rhoLiquid", 1000);
    nuL_ = dict.lookupOrDefault<scalar>("nuLiquid", 1.09e-6);
    rhoA_ = dict.lookupOrDefault<scalar>("rhoAir", 1);
    nuA_ = dict.lookupOrDefault<scalar>("nuAir", 1.48e-5);
    sigma_ = dict.lookupOrDefault<scalar>("sigma", 0.07);
    beta_ = dict.lookupOrDefault<scalar>("betaStar", 0.09);
    zones_ = dict.lookupOrDefault<wordList>("zones", wordList());

    writeDensityFields_ = dict.lookupOrDefault<bool>("writeDensityFields", true);
    // Read the actual case motion dictionary, including its #includes.
    IFstream motionStream
    (
        time_.globalPath()/time_.constant()/"dynamicMeshDict"
    );
    if (!motionStream.good())
    {
        FatalErrorInFunction << "Cannot read dynamicMeshDict"
            << exit(FatalError);
    }
    dictionary motion(motionStream);
    const dictionary& oscillation = motion.subDict("oscillation");
    const word motionType(oscillation.lookup("solidBodyMotionFunction"));
    if (motionType != "oscillatingCOSLinearMotion")
    {
        FatalErrorInFunction << "Expected oscillatingCOSLinearMotion"
            << exit(FatalError);
    }
    const dictionary& coeffs =
        oscillation.subDict("oscillatingCOSLinearMotionCoeffs");
    const vector amplitude(coeffs.lookup("amplitude"));
    const vector shift = coeffs.lookupOrDefault<vector>("verticalShift", vector::zero);
    if (mag(amplitude.y()) + mag(amplitude.z()) > SMALL)
    {
        FatalErrorInFunction << "Only constant x amplitude is supported"
            << exit(FatalError);
    }
    Ax_ = amplitude.x();
    omega_ = readScalar(coeffs.lookup("omega"));
    phase_ = coeffs.lookupOrDefault<scalar>("phaseShift", 0);
    shift_ = shift.x();
    Info<< "Energy audit motion: Ax=" << Ax_ << " Omega=" << omega_
        << " phaseShift=" << phase_ << " shiftX=" << shift_ << nl;
    if (rhoL_ <= 0 || rhoA_ <= 0 || nuL_ <= 0 || nuA_ <= 0 || beta_ < 0)
    {
        FatalErrorInFunction << "Invalid material properties" << exit(FatalError);
    }
    forAll(zones_, zi)
    {
        if (mesh_.cellZones().findZoneID(zones_[zi]) < 0)
        {
            FatalErrorInFunction << "Missing cellZone " << zones_[zi]
                << exit(FatalError);
        }
    }
    // Columns: volume, water mass, mixture mass, Ekin, Epot, Esurf, Ek,
    // Dmol, Peddy, Deps, Pin. Integrate powers only (columns 7..10).
    prev_.setSize(1 + zones_.size());
    integral_.setSize(1 + zones_.size());
    forAll(prev_, i)
    {
        prev_[i] = scalarField(11, 0);
        integral_[i] = scalarField(11, 0);
    }
    if (mesh_.foundObject<volVectorField>("U"))
    {
        const scalar arg = omega_*(time_.value() + phase_);
        updateRelative(mesh_.lookupObject<volVectorField>("U"), Ax_*omega_*sin(arg));
    }
    return true;
}

void Foam::functionObjects::sloshingSurgeEnergy::updateRelative
(
    const volVectorField& U, scalar vb
)
{
    const dimensionedVector vbDim("bodyVelocity", dimVelocity, vector(vb,0,0));
    if (!Urel_.valid())
    {
        Urel_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    "Urel", time_.timeName(), mesh_,
                    IOobject::NO_READ, IOobject::AUTO_WRITE
                ),
                U - vbDim
            )
        );
    }
    else
    {
        Urel_() = U - vbDim;
    }
}

bool Foam::functionObjects::sloshingSurgeEnergy::execute()
{
    const scalar t = time_.value();
    const scalar arg = omega_*(t + phase_);
    // Custom motion returns translation -displacement.
    const scalar xb = -Ax_*cos(arg) - shift_;
    const scalar vb = Ax_*omega_*sin(arg);
    const scalar ab = Ax_*sqr(omega_)*cos(arg);

    const volVectorField& U = mesh_.lookupObject<volVectorField>("U");
    updateRelative(U, vb);
    const volScalarField& a = mesh_.lookupObject<volScalarField>("alpha.water");
    const volScalarField& k = mesh_.lookupObject<volScalarField>("k");
    const volScalarField& om = mesh_.lookupObject<volScalarField>("omega");
    const volScalarField& nut = mesh_.lookupObject<volScalarField>("nut");
    const vector g =
        time_.lookupObject<uniformDimensionedVectorField>("g").value();
    if (mag(g.x()) > SMALL)
    {
        FatalErrorInFunction << "This audit assumes horizontal x surge (g.x=0)"
            << exit(FatalError);
    }
    const tmp<volScalarField> ts2 = magSqr(dev(symm(fvc::grad(U))));
    const tmp<volScalarField> tg = mag(fvc::grad(a));
    const volScalarField& s2 = ts2();
    const volScalarField& ga = tg();


    List<scalarField> cur(1 + zones_.size());
    forAll(cur, i) cur[i] = scalarField(11, 0);

    auto addCell = [&](const label c, scalarField& v)
    {
        const scalar ac = a[c];
        const scalar rho = ac*rhoL_ + (1-ac)*rhoA_;
        const scalar mu = ac*rhoL_*nuL_ + (1-ac)*rhoA_*nuA_;
        const scalar V = mesh_.V()[c];
        const vector ur = Urel_()[c];
        v[0] += V;
        v[1] += ac*rhoL_*V;
        v[2] += rho*V;
        v[3] += 0.5*rho*magSqr(ur)*V;
        v[4] += -rho*(mesh_.C()[c] & g)*V;
        v[5] += sigma_*ga[c]*V;
        v[6] += rho*k[c]*V;
        v[7] += 2*mu*s2[c]*V;
        v[8] += 2*rho*max(nut[c], scalar(0))*s2[c]*V;
        v[9] += rho*beta_*max(k[c], scalar(0))*max(om[c], scalar(0))*V;
        v[10] += -rho*ab*ur.x()*V;
    };
    forAll(mesh_.V(), c) addCell(c, cur[0]);
    forAll(zones_, zi)
    {
        const label id = mesh_.cellZones().findZoneID(zones_[zi]);
        const cellZone& z = mesh_.cellZones()[id];
        forAll(z, j) addCell(z[j], cur[zi+1]);
    }
    forAll(cur, i)
    {
        forAll(cur[i], j) reduce(cur[i][j], sumOp<scalar>());
    }

    if (!havePrev_)
    {
        prev_ = cur;
        prevTime_ = t;
        havePrev_ = true;
    }
    else
    {
        const scalar dt = t - prevTime_;
        if (dt > 0)
        {
            forAll(cur, i)
            {
                for (label j=7; j<11; ++j)
                    integral_[i][j] += 0.5*(prev_[i][j]+cur[i][j])*dt;
            }
        }
        else if (dt < 0)
        {
            FatalErrorInFunction << "Time moved backwards" << exit(FatalError);
        }
        prev_ = cur;
        prevTime_ = t;
    }

    if (writeDensityFields_ && time_.writeTime())
    {
        const dimensionSet dims(1,-1,-3,0,0,0,0);
        const dimensionedScalar zero("zero", dims, 0);
        auto makeField = [&](const word& name) -> autoPtr<volScalarField>
        {
            return autoPtr<volScalarField>
            (
                new volScalarField
                (
                    IOobject(name, time_.timeName(), mesh_,
                        IOobject::NO_READ, IOobject::NO_WRITE, false),
                    mesh_, zero
                )
            );
        };
        autoPtr<volScalarField> dm = makeField("DmolDensity");
        autoPtr<volScalarField> pe = makeField("PeddyDensity");
        autoPtr<volScalarField> de = makeField("DepsDensity");
        autoPtr<volScalarField> dtot = makeField("DissDensity");
        forAll(a, c)
        {
            const scalar ac = a[c];
            const scalar rho = ac*rhoL_ + (1-ac)*rhoA_;
            const scalar mu = ac*rhoL_*nuL_ + (1-ac)*rhoA_*nuA_;
            dm()[c] = 2*mu*s2[c];
            pe()[c] = 2*rho*max(nut[c], scalar(0))*s2[c];
            de()[c] = rho*beta_*max(k[c], scalar(0))*max(om[c], scalar(0));
            dtot()[c] = dm()[c] + de()[c];
        }
        dm().write();
        pe().write();
        de().write();
        dtot().write();
    }

    if (Pstream::master())
    {
        if (!stream_.valid())
        {
            mkDir(outDir_);
            const fileName path(outDir_/"energy.dat");
            if (isFile(path))
            {
                FatalErrorInFunction << "Output exists: " << path
                    << ". Move previous results before restarting at this time."
                    << exit(FatalError);
            }
            stream_.reset(new OFstream(path));
            stream_() << "# time scope xb vb ab volume massWater massMix "
                << "EkinRel Epot Einterface Ek Dmol Peddy Deps Pin "
                << "cumDmol cumPeddy cumDeps cumWin Pdiss cumDiss" << endl;
            OFstream motionOut(outDir_/"motionParameters.dat");
            motionOut << "# Ax Omega phaseSeconds shiftX" << endl
                << setprecision(15) << Ax_ << ' ' << omega_ << ' '
                << phase_ << ' ' << shift_ << endl;
        }
        OFstream& os = stream_();
        os << setprecision(15);
        forAll(cur, i)
        {
            const word tag = i == 0 ? word("all") : zones_[i-1];
            os << t << ' ' << tag << ' ' << xb << ' ' << vb << ' ' << ab;
            forAll(cur[i], j) os << ' ' << cur[i][j];
            for (label j=7; j<11; ++j) os << ' ' << integral_[i][j];
            os << ' ' << cur[i][7]+cur[i][9] << ' '
                << integral_[i][7]+integral_[i][9] << endl;
        }
    }
    return true;
}
