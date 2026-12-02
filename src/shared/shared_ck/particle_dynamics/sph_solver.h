/* ------------------------------------------------------------------------- *
 *                                SPHinXsys                                  *
 * ------------------------------------------------------------------------- *
 * SPHinXsys (pronunciation: s'finksis) is an acronym from Smoothed Particle *
 * Hydrodynamics for industrial compleX systems. It provides C++ APIs for    *
 * physical accurate simulation and aims to model coupled industrial dynamic *
 * systems including fluid, solid, multi-body dynamics and beyond with SPH   *
 * (smoothed particle hydrodynamics), a meshless computational method using  *
 * particle discretization.                                                  *
 *                                                                           *
 * SPHinXsys is partially funded by German Research Foundation               *
 * (Deutsche Forschungsgemeinschaft) DFG HU1527/6-1, HU1527/10-1,            *
 *  HU1527/12-1 and HU1527/12-4.                                             *
 *                                                                           *
 * Portions copyright (c) 2017-2025 Technical University of Munich and       *
 * the authors' affiliations.                                                *
 *                                                                           *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may   *
 * not use this file except in compliance with the License. You may obtain a *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.        *
 *                                                                           *
 * ------------------------------------------------------------------------- */
/**
 * @file 	sph_solver.h
 * @brief 	Here we define the execution policy relevant to parallel computing.
 * @details This analog of the standard library on the same functions.
 * @author	Xiangyu Hu and  Fabien Pean
 */

#ifndef SPH_SOLVER_H
#define SPH_SOLVER_H

#include "base_dynamics.h"
#include "execution_policy.h"
#include "ownership.h"
#include "sphinxsys_containers.h"

#include <cstdint>
#include <functional>
#include <queue>

namespace SPH
{
using namespace execution;

class SPHSystem;
template <typename T>
class SingleVariable;
template <class ExecutionPolicy>
class ParticleMethodContainer;
class EventScheduler
{
  public:
    using Callback = std::function<void()>;
    // Schedule a callback at an absolute simulation time.
    void schedule(Real time, Callback cb);
    // Execute every event whose time is ≤ current_time, and remove them from the queue.
    void processEventsUpTo(Real current_time);
    bool empty() const { return queue_.empty(); }

  private:
    struct Event
    {
        Real time_;
        UnsignedInt order_;   // tie-breaker for simultaneous events
        mutable Callback cb_; // mutable to allow move on top() (which is const)
        bool operator<(const Event &other) const;
    };

    std::priority_queue<Event> queue_;
    UnsignedInt nextOrder_ = 0;
};

class IteravtiveStepper
{
  public:
    IteravtiveStepper() {};
    virtual ~IteravtiveStepper() {};
    bool isFirstComputingStep() const { return iteration_step_ == first_computing_step_; };
    UnsignedInt getIterationStep() const { return iteration_step_; };
    UnsignedInt incrementIterationStep() { return ++iteration_step_; };
    bool isScreeningStep() const { return (iteration_step_ % screening_interval_ == 0); };

  protected:
    UnsignedInt iteration_step_{0};
    UnsignedInt first_computing_step_{0};
    UnsignedInt screening_interval_{100};
};

class TimeStepper : public IteravtiveStepper
{
  public:
    TimeStepper(SPHSystem &sph_system);
    virtual ~TimeStepper() {};

    EventScheduler &getEventScheduler() { return event_scheduler_; }
    bool isEndTime(Real end_time);
    void setPhysicalTime(Real time);
    Real getPhysicalTime();
    void setInitialGlobalTimeStepSize(Real initial) { initial_global_dt_ = initial; };
    bool isGlobalTimeStepSizeTooSmall(Real dt) { return (dt < 0.2 * initial_global_dt_); };
    Real getGlobalTimeStepSize();
    Real getPhysicalTimeWithScalingRef();
    Real getGlobalTimeStepSizeWithScalingRef();
    Real incrementPhysicalTime(Real global_time_step);
    Real incrementPhysicalTime(BaseDynamics<Real> &step_evaluator);
    void setRestartStep(UnsignedInt restart_step);
    UnsignedInt getScreeningInterval() const { return screening_interval_; }
    UnsignedInt getObservationInterval() const { return observation_interval_; }
    void setScreeningInterval(UnsignedInt interval) { screening_interval_ = interval; }
    void setObservationInterval(UnsignedInt interval) { observation_interval_ = interval; }
    bool isObservationStep() const { return (iteration_step_ % observation_interval_ == 0); }

    template <class Integrator>
    UnsignedInt integrateMatchedTimeInterval( // designed to avoid too small last step
        Real interval, BaseDynamics<Real> &step_evaluator, const Integrator &integrator)
    {
        Real integrated_time_ = 0.0;
        UnsignedInt sub_step_count = 0;
        Real dt = step_evaluator.exec();

        constexpr Real TIME_STEP_SAFETY_FACTOR = 1.5; // Ensures the last step is not too small
        while (interval - integrated_time_ > TIME_STEP_SAFETY_FACTOR * dt)
        {
            integrator(dt);
            integrated_time_ += dt;
            sub_step_count++;
            dt = step_evaluator.exec();
        }

        if (interval - integrated_time_ > dt)
        {
            Real final_dt = 0.5 * (interval - integrated_time_);
            integrator(final_dt);
            integrator(final_dt);
            sub_step_count += 2;
        }
        else
        {
            integrator(interval - integrated_time_);
            sub_step_count++;
        }
        return sub_step_count;
    };

    UnsignedInt integrateMatchedTimeInterval(BaseDynamics<void> &integrator,
                                             Real interval, BaseDynamics<Real> &step_evaluator);

    template <class Integrator>
    void integrateMatchedTimeInterval(Real interval, int sub_division, const Integrator &integrator)
    {
        Real dt = interval / static_cast<Real>(sub_division);
        for (int i = 0; i < sub_division; ++i)
        {
            integrator(dt);
        }
    };

    void integrateMatchedTimeInterval(BaseDynamics<void> &integrator, Real interval, int sub_division = 1);

  public: // execution triggers for time stepping
    class TriggerByPhysicalTime
    {
      public:
        TriggerByPhysicalTime(TimeStepper &time_stepper, Real trigger_time);
        bool operator()();

      private:
        SingleVariable<Real> *sv_physical_time_;
        Real trigger_time_;
    };

    class TriggerByInterval
    {
      public:
        TriggerByInterval(TimeStepper &time_stepper, Real initial_interval = 0.0);
        void resetInitialInterval(Real initial_interval);
        bool operator()(BaseDynamics<Real> &interval_evaluator);
        bool operator()();
        Real getInterval() const;
        Real getIntervalWithScalingRef() const;
        void incrementPresentTime(Real dt);

      private:
        SingleVariable<Real> *sv_physical_time_;
        Real initial_interval_;
        Real present_time_, interval_;
    };

    TriggerByInterval &addTriggerByInterval(Real initial_interval = 0.0);
    TriggerByPhysicalTime &addTriggerByPhysicalTime(Real trigger_time);

  private:
    UniquePtrsKeeper<TriggerByInterval> execution_by_interval_keeper_;
    UniquePtrsKeeper<TriggerByPhysicalTime> execution_by_physical_time_keeper_;

  protected:
    EventScheduler event_scheduler_;
    StdVec<TriggerByInterval *> interval_executers_;
    StdVec<TriggerByPhysicalTime *> physical_time_executers_;
    Real initial_global_dt_, global_dt_;
    SingleVariable<Real> *sv_physical_time_;
    UnsignedInt observation_interval_{200};
};

using MainMethods = ParticleMethodContainer<MainExecutionPolicy>;
using HostMethods = ParticleMethodContainer<ParallelPolicy>;
using SequenceMethods = ParticleMethodContainer<SequencedPolicy>;

class SPHSolver
{
    UniquePtrKeeper<MainMethods> main_methods_keeper_;
    UniquePtrKeeper<HostMethods> host_methods_keeper_;
    UniquePtrKeeper<SequenceMethods> seq_methods_keeper_;

  public:
    SPHSolver(SPHSystem &sph_system);
    virtual ~SPHSolver();
    MainMethods &getMainMethodContainer();
    HostMethods &getHostMethodContainer();
    SequenceMethods &getSequenceMethodContainer();
    TimeStepper &getTimeStepper() { return time_stepper_; };
    IteravtiveStepper &getIterativeStepper() { return time_stepper_; };

  protected:
    SPHSystem &sph_system_;
    TimeStepper time_stepper_;
};
} // namespace SPH
#endif // SPH_SOLVER_H