#ifndef _DREAM_EQUATION_SYSTEM_HPP
#define _DREAM_EQUATION_SYSTEM_HPP

namespace DREAM { class EquationSystem; class Simulation; }

#include <map>
#include <string>
#include <vector>

#include "DREAM/EqsysInitializer.hpp"
#include "DREAM/Equations/AnalyticDistributionHottail.hpp"
#include "DREAM/Equations/CollisionQuantityHandler.hpp"
#include "DREAM/Equations/RunawayFluid.hpp"
#include "DREAM/Equations/RunawaySourceTermHandler.hpp"
#include "DREAM/Equations/SPIHandler.hpp"
#include "DREAM/MollerKernelHandler.hpp"
#include "DREAM/OtherQuantityHandler.hpp"
#include "DREAM/PostProcessor.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "DREAM/Settings/Settings.hpp"
#include "DREAM/Solver/Solver.hpp"
#include "DREAM/StepStateHolder.hpp"
#include "DREAM/TimeStepper/TimeStepper.hpp"
#include "DREAM/UnknownQuantityEquation.hpp"
#include "DREAM/Equations/SPIHandler.hpp"
#include "DREAM/Equations/BootstrapCurrent.hpp"
#include "DREAM/Equations/RunawaySourceTermHandler.hpp"
#include "FVM/BlockMatrix.hpp"
#include "FVM/Equation/Operator.hpp"
#include "FVM/FVMException.hpp"
#include "FVM/Grid/Grid.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "FVM/UnknownQuantity.hpp"
#include "FVM/UnknownQuantityHandler.hpp"
#include "DREAM/NBIHandler.hpp"
#include "FVM/QuantityData.hpp"


namespace DREAM {
    class EquationSystem {
    public:
        typedef void (*timestep_finished_func_t)(Simulation*);

    private:
        /// GRIDS
        /// NOTE: These are owned by the parent 'Simulation' object,
        /// and so we should not delete them in the EquationSystem object.
        FVM::Grid *scalarGrid = nullptr;
        FVM::Grid *fluidGrid = nullptr;
        FVM::Grid *hottailGrid = nullptr;
        FVM::Grid *runawayGrid = nullptr;

        enum OptionConstants::momentumgrid_type hottailGrid_type;
        enum OptionConstants::momentumgrid_type runawayGrid_type;

        IonHandler *ionHandler=nullptr;
        Solver *solver=nullptr;
        TimeStepper *timestepper=nullptr;
        Simulation *simulation=nullptr;
		ExternalIterator *extiter=nullptr;

        FVM::UnknownQuantityHandler unknowns;
        std::vector<UnknownQuantityEquation*> unknown_equations;
        std::vector<len_t> nontrivial_unknowns;
		std::vector<len_t> external_unknowns;

        CollisionQuantityHandler *cqh_hottail=nullptr;
        CollisionQuantityHandler *cqh_runaway=nullptr;

        PostProcessor *postProcessor = nullptr;
        RunawayFluid *REFluid = nullptr;
        SPIHandler *SPI = nullptr;
        BootstrapCurrent *bootstrap = nullptr;
        MollerKernelHandler *mollerKH = nullptr;
        Settings *settings = nullptr;
		std::vector<RunawaySourceTermHandler*> rsths;

        AnalyticDistributionRE *distRE = nullptr;
        AnalyticDistributionHottail *distHT = nullptr;

        OtherQuantityHandler *otherQuantityHandler=nullptr;

        std::string initializerFile;
        // Models used in this equation system which keep state from one
        // time step to the next that is not restored when a time step is
        // retried (as the adaptive time stepper does)
        std::string notRollbackSafe;
        // Models which keep information for each time step (see
        // StepStateHolder)
        std::vector<StepStateHolder*> stepStateHolders;
        std::vector<std::string> initializerFileIgnore;
        int_t initializerFileIndex=-1;

        real_t currentTime=0;
        std::vector<real_t> times;

        len_t matrix_size=0;

        real_t simulationTime = 0;
        bool timingStdout = false;
        bool timingFile = false;

        std::vector<timestep_finished_func_t> callbacks_timestepFinished;
        std::vector<void*> callbacks_timestepFinished_data;

    public:
        EqsysInitializer *initializer=nullptr;

        EquationSystem(FVM::Grid*, FVM::Grid*, enum OptionConstants::momentumgrid_type, FVM::Grid*, enum OptionConstants::momentumgrid_type, FVM::Grid*, Settings*);
        ~EquationSystem();
        FVM::Grid *GetScalarGrid() { return this->scalarGrid; }
        FVM::Grid *GetFluidGrid() { return this->fluidGrid; }
        FVM::Grid *GetHotTailGrid() { return this->hottailGrid; }
        FVM::Grid *GetRunawayGrid() { return this->runawayGrid; }

        real_t GetCurrentTime() const { return this->currentTime; }
        real_t GetMaxTime() const;

        enum OptionConstants::momentumgrid_type GetHotTailGridType()
        { return this->hottailGrid_type; }
        enum OptionConstants::momentumgrid_type GetRunawayGridType()
        { return this->runawayGrid_type; }

        bool HasInitialValue(const len_t unknId) const { return this->unknowns.HasInitialValue(unknId); }
        bool HasHotTailGrid() const { return (this->hottailGrid != nullptr); }
        bool HasRunawayGrid() const { return (this->runawayGrid != nullptr); }

        CollisionQuantityHandler *GetHotTailCollisionHandler() { return this->cqh_hottail; }
        CollisionQuantityHandler *GetRunawayCollisionHandler() { return this->cqh_runaway; }

        PostProcessor *GetPostProcessor() { return this->postProcessor; }
        RunawayFluid *GetREFluid() { return this->REFluid; }
        SPIHandler *GetSPIHandler() { return this->SPI; }

        /**
         * Register a model which keeps state from one time step to the next
         * that is not restored when a time step is retried. Such models
         * cannot yet be used with the adaptive time stepper.
         */
        void AddNotRollbackSafe(const std::string &model) {
            if (this->notRollbackSafe.find(model) != std::string::npos)
                return;
            if (!this->notRollbackSafe.empty())
                this->notRollbackSafe += ", ";
            this->notRollbackSafe += model;
        }
        const std::string &GetNotRollbackSafe() const { return this->notRollbackSafe; }

        /**
         * Register a model which keeps information for each time step,
         * which the adaptive time stepper tells which step its kept
         * solution comes from (see StepStateHolder).
         */
        void AddStepStateHolder(StepStateHolder *h) { this->stepStateHolders.push_back(h); }
        const std::vector<StepStateHolder*> &GetStepStateHolders() const { return this->stepStateHolders; }
        BootstrapCurrent *GetBootstrap() { return this->bootstrap; }
        const MollerKernelHandler *GetMollerKernelHandler() { return this->mollerKH; }
        Settings *GetSettings() { return this->settings; }

        DREAM::NBIHandler *NBI_handler=nullptr;
        AnalyticDistributionRE *GetAnalyticREDistribution() { return this->distRE;}
        AnalyticDistributionHottail *GetAnalyticHottailDistribution() { return this->distHT;}

        OtherQuantityHandler *GetOtherQuantityHandler() { return this->otherQuantityHandler; }

        FVM::UnknownQuantity *GetUnknown(const len_t i) { return unknowns.GetUnknown(i); }
        FVM::UnknownQuantityHandler *GetUnknownHandler() { return &unknowns; }
        IonHandler *GetIonHandler() { return this->ionHandler; }
        std::vector<len_t> *GetNonTrivialUnknowns() { return &nontrivial_unknowns; }
		std::vector<len_t> *GetExternallyIteratedUnknowns() { return &external_unknowns; }
        UnknownQuantityEquation *GetEquation(const len_t i) { return unknown_equations.at(i); }
        std::vector<UnknownQuantityEquation*> *GetEquations() { return &unknown_equations; }
        Simulation *GetSimulation() { return this->simulation; }
        TimeStepper *GetTimeStepper() { return this->timestepper; }

        std::vector<real_t>& GetTimes() { return this->times; }

        real_t *GetUnknownData(const len_t i) { return unknowns.GetUnknownData(i); }
        len_t GetUnknownID(const std::string& name) { return unknowns.GetUnknownID(name); }
        len_t GetNUnknowns() const { return this->unknowns.GetNUnknowns(); }

        const FVM::Operator *GetOperator(len_t blockrow, len_t blockcol) {
            return unknown_equations[blockrow]->GetOperator(blockcol);
        }

        void ProcessSystem(const real_t);

        // Add an unknown to the equation system
        len_t SetUnknown(const std::string& name, const std::string& desc, FVM::Grid *grid, const len_t nMultiples=1)
        { return unknowns.InsertUnknown(name, desc, grid, nMultiples); }

        // Set the equation for the specified unknown (blockrow),
        // in the specified block matrix column (blockcol).
        void SetOperator(len_t blockrow, len_t blockcol, FVM::Operator *eqn, const std::string& desc="", const bool solvedExternally=false);
        //{ return unknowns.SetEquation(blockrow, blockcol, eqn); }

        // Set equation by name of the unknown
        // NOTE: These are slower and should be used only when
        // performance is not a concern
        void SetOperator(len_t blockrow, const std::string&, FVM::Operator*, const std::string& desc="", const bool solvedExternally=false);
        void SetOperator(const std::string&, len_t blockcol, FVM::Operator*, const std::string& desc="", const bool solvedExternally=false);
        void SetOperator(const std::string&, const std::string&, FVM::Operator*, const std::string& desc="", const bool solvedExternally=false);

        void SetHotTailCollisionHandler(CollisionQuantityHandler *cqh) {
            this->cqh_hottail = cqh;
            this->initializer->SetHottailCollisionHandler(cqh);
        }
        void SetRunawayCollisionHandler(CollisionQuantityHandler *cqh) {
            this->cqh_runaway = cqh;
            this->initializer->SetRunawayCollisionHandler(cqh);
        }

        void SetPostProcessor(PostProcessor *pp)
        { this->postProcessor = pp; }

        void SetREFluid(RunawayFluid *REF) {
            this->REFluid = REF;
            this->initializer->SetRunawayFluid(REF);
        }

        void SetSPIHandler(SPIHandler *SPI) {
            this->SPI = SPI;
        }

        void SetBootstrap(BootstrapCurrent *bootstrap) {
            this->bootstrap = bootstrap;
        }

        void SetMollerKernelHandler (MollerKernelHandler *MKH) {
            this->mollerKH = MKH;
        }

        void SetAnalyticDists(AnalyticDistributionRE *RE, AnalyticDistributionHottail *HT){
            this->distRE = RE;
            this->distHT = HT;
        }
        bool HasAnalyticHottail() {return distHT != nullptr;}

        void SetInitialValue(const len_t, const real_t*, const real_t t0=0);
        void SetInitialValue(const std::string&, const real_t*, const real_t t0=0);
		void ResetInitialValue(const len_t);
		void ResetInitialValue(const std::string&);

        void SetInitializerFile(const std::string& n, const int_t tidx=-1) {
            this->initializerFile = n;
            this->initializerFileIndex = tidx;
        }
        void SetInitializerFile(const std::string& n, std::vector<std::string>& l, const int_t tidx=-1) {
            this->SetInitializerFile(n, tidx);
            this->initializerFileIgnore = l;
        }
		void SetInitializerSolver(
			const len_t maxiter, const real_t reltol,
			enum OptionConstants::linear_solver linear_solver,
			enum OptionConstants::linear_solver backup_solver,
			bool verbose
		) {
			this->initializer->SetSolver(
				maxiter, reltol, linear_solver,
				backup_solver, verbose
			);
		}
        void SetIonHandler(IonHandler *ih) {
            this->ionHandler = ih;
            this->initializer->SetIonHandler(ih);
        }
        void SetOtherQuantityHandler(OtherQuantityHandler *oqh) { this->otherQuantityHandler = oqh; }
        void SetSolver(Solver*);
        void SetTimeStepper(TimeStepper *ts) { this->timestepper = ts; }
        void SetSimulation(Simulation *sim) { this->simulation = sim; }
		void AddRunawaySourceTermHandler(RunawaySourceTermHandler *rsth) { this->rsths.push_back(rsth); }

        void SaveSolverData(SFile *sf, const std::string& n);
        void SaveTimings(SFile*, const std::string&);

        void Solve();
        // Info routines
		void PrintExternallyIteratedUnknowns();
        void PrintNonTrivialUnknowns();
        void PrintTrivialUnknowns();

        void SetTiming(bool stdout, bool file) {
            this->timingStdout = stdout;
            this->timingFile = file;
        }

        void TimestepFinished();
        void RegisterCallback_TimestepFinished(timestep_finished_func_t);
        void RegisterCallback_IterationFinished(Solver::iteration_finished_func_t);
    };

    class EquationSystemException : public DREAM::FVM::FVMException {
    public:
        template<typename ... Args>
        EquationSystemException(const std::string &msg, Args&& ... args)
            : FVMException(msg, std::forward<Args>(args) ...) {
            AddModule("EquationSystem");
        }
    };
}

#endif/*_DREAM_EQUATION_SYSTEM_HPP*/
