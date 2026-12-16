#include "sph_solver.h"

#include "sph_system.h"

namespace SPH
{
//=================================================================================================//
TimeStepper::TimeStepper(SPHSystem &sph_system)
    : global_dt_(0.0), sv_physical_time_(&sph_system.svPhysicalTime()){}
//=================================================================================================//
void TimeStepper::setRestartStep(UnsignedInt restart_step)
{
    first_computing_step_ = restart_step;
    iteration_step_ = restart_step;
}
//=================================================================================================//
TimeStepper::TriggerByPhysicalTime::
    TriggerByPhysicalTime(TimeStepper &time_stepper, Real trigger_time)
    : sv_physical_time_(time_stepper.sv_physical_time_),
      trigger_time_(trigger_time) {}
//=================================================================================================//
bool TimeStepper::TriggerByPhysicalTime::operator()()
{
    return sv_physical_time_->getValue() > trigger_time_;
}
//=================================================================================================//
TimeStepper::TriggerByInterval::TriggerByInterval(TimeStepper &time_stepper, Real initial_interval)
    : sv_physical_time_(time_stepper.sv_physical_time_),
      present_time_(0.0), interval_(initial_interval) {}
//=================================================================================================//
bool TimeStepper::TriggerByInterval::operator()(BaseDynamics<Real> &interval_evaluator)
{
    if (present_time_ > interval_)
    {
        present_time_ = 0.0;
        interval_ = interval_evaluator.exec();
        return true;
    }
    return false;
}
//=================================================================================================//
bool TimeStepper::TriggerByInterval::operator()()
{
    if (present_time_ > interval_)
    {
        present_time_ = 0.0;
        return true;
    }
    return false;
}
//=================================================================================================//
Real TimeStepper::TriggerByInterval::getInterval() const
{
    return interval_;
}
Real TimeStepper::TriggerByInterval::getIntervalWithScalingRef() const
{
    return getInterval() * sv_physical_time_->getScalingRef();
}
//=================================================================================================//
void TimeStepper::TriggerByInterval::setInterval(Real interval)
{
    interval_ = interval;
}
//=================================================================================================//
void TimeStepper::TriggerByInterval::incrementPresentTime(Real dt)
{
    present_time_ += dt;
}
//=================================================================================================//
Real TimeStepper::incrementPhysicalTime(Real global_time_step)
{
    global_dt_ = global_time_step;
    // Accumulate in double, then publish to Real (may be float). Avoids float32
    // stalls at large t (classic symptom: UI/log stuck at t=8192 while N keeps rising).
    physical_time_accum_ += static_cast<double>(global_dt_);
    sv_physical_time_->setValue(static_cast<Real>(physical_time_accum_));
    for (auto &interval_executor : interval_executers_)
    {
        interval_executor->incrementPresentTime(global_dt_);
    }
    return global_dt_;
}
//=================================================================================================//
Real TimeStepper::incrementPhysicalTime(BaseDynamics<Real> &step_evaluator)
{
    return incrementPhysicalTime(step_evaluator.exec());
}
//=================================================================================================//
UnsignedInt TimeStepper::integrateMatchedTimeInterval(
    BaseDynamics<void> &integrator, Real interval, BaseDynamics<Real> &step_evaluator)
{
    return integrateMatchedTimeInterval(
        interval, step_evaluator, [&](Real dt)
        { integrator.exec(dt); });
}
//=================================================================================================//
void TimeStepper::integrateMatchedTimeInterval(
    BaseDynamics<void> &integrator, Real interval, int sub_division)
{
    integrateMatchedTimeInterval(
        interval, sub_division, [&](Real dt)
        { integrator.exec(dt); });
}
//=================================================================================================//
TimeStepper::TriggerByInterval &TimeStepper::addTriggerByInterval(Real initial_interval)
{

    TriggerByInterval *interval_executor =
        execution_by_interval_keeper_.createPtr<TriggerByInterval>(*this, initial_interval);
    interval_executers_.push_back(interval_executor);
    return *interval_executor;
}
//=================================================================================================//
TimeStepper::TriggerByPhysicalTime &TimeStepper::addTriggerByPhysicalTime(Real trigger_time)
{

    TriggerByPhysicalTime *executor =
        execution_by_physical_time_keeper_.createPtr<TriggerByPhysicalTime>(*this, trigger_time);
    physical_time_executers_.push_back(executor);
    return *executor;
}
//=================================================================================================//
bool TimeStepper::isEndTime(Real end_time)
{
    return physical_time_accum_ >= static_cast<double>(end_time);
}
//=================================================================================================//
void TimeStepper::setPhysicalTime(Real time)
{
    physical_time_accum_ = static_cast<double>(time);
    sv_physical_time_->setValue(time);
}
//=================================================================================================//
Real TimeStepper::getPhysicalTime()
{
    // Prefer accumulator so callers see monotonic progress under float Real.
    return static_cast<Real>(physical_time_accum_);
}
//=================================================================================================//
Real TimeStepper::getGlobalTimeStepSize()
{
    return global_dt_;
}
//=================================================================================================//
Real TimeStepper::getPhysicalTimeWithScalingRef()
{
    return sv_physical_time_->getValueWithScalingRef();
}
//=================================================================================================//
Real TimeStepper::getGlobalTimeStepSizeWithScalingRef()
{
    return getGlobalTimeStepSize() * sv_physical_time_->getScalingRef();
}
//=================================================================================================//
} // namespace SPH