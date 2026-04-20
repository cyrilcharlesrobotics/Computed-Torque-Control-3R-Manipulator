# Computed Torque Control of a 3R Manipulator with Trapezoidal and Smoothed Trajectory Planning (MATLAB/Simulink)

## Description
This project implements a complete control pipeline for a 3R planar manipulator using MATLAB and Simulink. It includes dynamic modeling, inverse kinematics, Jacobian-based velocity mapping, and a computed torque controller (CTC) for accurate trajectory tracking.

Both classical trapezoidal and smoothed trapezoidal (continuous acceleration) trajectory profiles are implemented and compared. The smoothed profile ensures bounded jerk and reduced torque peaks, improving actuator feasibility.

The controller is validated in simulation with joint-space tracking, torque analysis, and Cartesian error evaluation.

## Key Features
- Dynamic modeling using Lagrangian formulation  
- Inverse kinematics with configuration selection (elbow-up / elbow-down)  
- Jacobian-based velocity and acceleration mapping  
- Computed Torque Control (CTC) with joint-space PD  
- Trapezoidal trajectory generation  
- Smoothed trapezoidal trajectory with continuous acceleration  
- Torque analysis and actuator feasibility consideration  
- Full Simulink implementation of closed-loop control
