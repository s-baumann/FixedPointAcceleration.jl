"""
    execute_function_safely(Func::Function, x::Array{T,1}; type_check::Bool = false, quiet_errors::Bool = true) where T<:Number
This function creates a function that executes the function for which a fixed point is sought. It is a helper function that is not exported.
### Inputs
 * `Func` - The function input to fixed_point
 * `x` - The point at which to evaluate the function.
 * `type_check` - Should the type stability of the function be checked and a error reported in an input vector of Ints turns into a vector of floats (for instance)
### Returns
 * A `FunctionEvaluationResult`
### Examples
    Func(x) = sqrt(x)
    execute_function_safely(Func, [-1.0,0.0,1.0])
    execute_function_safely(Func,[Missing(),0.0,1.0])
    execute_function_safely(Func,[7.0,0.0,1.0])
    execute_function_safely(Func,[NaN,0.0,1.0])
    execute_function_safely(Func,[Inf,0.0,1.0])
    execute_function_safely(Func,-1.0)
    execute_function_safely(Func,Missing())
    execute_function_safely(Func,1.0)
    execute_function_safely(Func,NaN)
    execute_function_safely(Func,Inf)
"""
function execute_function_safely(Func::Function, x::Array{T,1}; type_check::Bool = false, quiet_errors::Bool = true) where T<:Number
    # Check input
    if any(isnan, x)
        return FunctionEvaluationResult(x, missing, :InputNAsDetected)
    elseif any(isinf, x)
        return FunctionEvaluationResult(x, missing, :InputInfsDetected)
    end
    # Run function.
    tf_full_result = missing
    if quiet_errors
        try
            tf_full_result =  Func(copy(x))
        catch
            return FunctionEvaluationResult(x, missing, :ErrorExecutingFunction)
        end
    else
        tf_full_result =  Func(copy(x))
    end

    side_effect_to_report = missing
    tf_result = missing
    # Now we if tf_full_result is an array then it is the normal case.
    if isa(tf_full_result,Vector)
        tf_result = tf_full_result
    elseif isa(tf_full_result,Tuple) && (length(tf_full_result) == 2) && ((isa(tf_full_result[1],Vector) & isa(tf_full_result[2],NamedTuple)))
        tf_result = tf_full_result[1]
        side_effect_to_report = tf_full_result[2]
    else
        error("This function returned a $(typeof(tf_full_result)). The Fixedpoint function can only return a vector or a tuple of which the first entry is the vector for which a fixedpoint is sought and the second is a namedtuple (the contents of which are output for the user but are not used in fixed point acceleration).")
    end
    # Check Output and return.
    if any(ismissing, tf_result)
        return FunctionEvaluationResult(x, tf_result, :OutputMissingsDetected      , side_effect_to_report)
    elseif any(isnan, tf_result)
        return FunctionEvaluationResult(x, tf_result, :OutputNAsDetected           , side_effect_to_report)
    elseif any(isinf, tf_result)
        return FunctionEvaluationResult(x, tf_result, :OutputInfsDetected          , side_effect_to_report)
    elseif (length(tf_result) != length(x))
        return FunctionEvaluationResult(x, tf_result, :LengthOfOutputNotSameAsInput, side_effect_to_report)
    elseif type_check & (!isa(tf_result[1], T))
        return FunctionEvaluationResult(x, tf_result, :FunctionIsNotTypeStable     , side_effect_to_report)
    else
        return FunctionEvaluationResult(x, tf_result, :NoError                     , side_effect_to_report)
    end
end

function _default_convergence_metric(input, output)
    m = zero(real(eltype(input)))
    @inbounds for i in eachindex(input, output)
        d = abs(output[i] - input[i])
        m = ifelse(d > m, d, m)
    end
    return m
end

"""
    fixed_point(func::Function, previous_FixedPointResults::FixedPointResults;
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = supnorm(input::Array, output::Array) = maximum(abs.(output .- input)),
                    ConvergenceMetricThreshold::R = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0),
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false) where R<:Real
    fixed_point(func::Function, Inputs::Array{T, 1};
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = supnorm(input::Array, output::Array) = maximum(abs.(output .- input)),
                    ConvergenceMetricThreshold::Real = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0),
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false) where T<:Real
    fixed_point(func::Function, Inputs::Real;
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = supnorm(input::Array, output::Array) = maximum(abs.(output .- input)),
                    ConvergenceMetricThreshold::Real = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0),
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false)
    fixed_point(func::Function, Inputs::Array{T, 2}; Outputs::Array{T,2} = Array{T,2}(undef,size(Inputs)[1],0),
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = supnorm(input::Array, output::Array) = maximum(abs.(output .- input)),
                    ConvergenceMetricThreshold::Real = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0),
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false, other_outputs::Union{Missing,NamedTuple} = missing) where T<:Real where R<:Real

A function for finding the fixed point of another function
### Inputs
 *  `func` - This is the function for which a fixed point is sought. This function must take and return a vector of the same size dimension.
 *  `Inputs` - This can be either a 1D-vector of values that is an initial guess for a fixed point or it can be an N x A matrix of previous inputs for which corresponding outputs are available. In this case N is the dimensionality of the fixed point vector you are seeking (Hence each column is a matrix that is input to f) and A is the number of previous Inputs/Outputs that are being provided to the fixed point. Where a matrix is input, a corresponding outputs must be provided or the last column of the outputs matrix is taken as a startpoint guess and the rest of the inputs and output matrices are discarded.
 *  `Outputs` - This is a matrix of the Function values for each column of the input. It must be provided so that column k of the outputs matrix is equal to Function(Column k of inputs matrix).
 *  `Algorithm` - This is the fixed point Algorithm to be used. It can be :Anderson, :Simple, :Aitken, :Newton, :MPE, :RRE, :VEA or :SEA. See documentation and references to see explanations of these Algorithms.
 *  `ConvergenceMetric` - This is a function that takes in a vector of inputs and a table of outputs and returns a scalar. This scalar should be low when convergence is close to being achieved. By default this is the maximum residual by absolute value (the sup norm in the space of residuals).
 *  `ConvergenceMetricThreshold` - This is the threshold for terminating the algorithm. The algorithm will terminate when the scalar that ConvergenceMetric returns is less than ConvergenceMetricThreshold. This can be set to a negative number in which case the algorithm will run until MaxIter is hit or an error occurs (Note that an error is likely in trying to use any Algorithm other than "Simple" when a fixed point is already found).
 *  `MaxIter` - This is the maximum number of iterates that will be undertaken.
 *  `MaxM` - This is the maximum number of saved iterates that are used in the Anderson algorithm. It has no effect if another Algorithm is chosen. Note that the number of previous iterates that will actually be used is the minimum of MaxIter, the dimensionality of the f's vector and the number of inputs that have been tried to  previously (the width of the Outputs matrix at each given stage of the algorithm). If PrintReports = TRUE, the number of previous iterates actually used is reported as the algorithm is running.
 *  `ExtrapolationPeriod` - This is the number of simple iterates to perform before extrapolating. This is used for the MPE, RRE, VEA and SEA Algorithms and has no effect if another Algorithm is chosen Where an epsilon algorithm is used this should be a multiple of 2, ie (4,6,8,etc).
 *  `Dampening` - This is the dampening parameter. By default it is 1 which means no dampening takes place. It can also be less than 1 (indicating dampening) or more than 1 (indicating extrapolation).
 * `Dampening_With_Input` - This is a boolean that indicates whether the dampening parameter should be multiplied by the input (if true) or the output of the most recent iterate. Note that for the :Simple algorithm the proposal is the output of the most recent iterate, so dampening is always done with the input (dampening with the output would have no effect).
 *  `PrintReports` - This is a boolean describing whether to print ongoing ConvergenceMetric values for each iterate.
 *  `ReportingSigFig` - This is the number of significant figures that will be used in printing the convergence values to the console (only if PrintReports is TRUE).
 *  `ReplaceInvalids` - Sometimes an acceleration algorithm proposed a vector with an invalid coordinate (NaN, Inf or missing). This parameter can be set to :ReplaceInvalids (to replace invalid coordinates by the simple iterate values), :ReplaceVector (to replace entire vector with a simple iterate) or :NoAction (where an imminent error will occur).
 *  `ConditionNumberThreshold` - This is a threshold for what condition number is acceptable for solving the least squares problem for the Anderson Algorithm. If the condition number is larger than this threshold then fewer previous iterates will be used in solving the problem. This has no effect unless the :Anderson Algorithm is used.
 *  `quiet_errors` - If true the function will return everything already calculated as soon as an error occurs. The callstack that lead to the error is not returned however. If false an error will be thrown with a callstack.
 *  `other_outputs` - This allows you to pass in side products (as in Other_Output_ in a FixedPointResults struct). It is only used if the FixedPointResults that is input has already found a fixedpoint.
### Returns
 * A `FixedPointResults` struct containing the fixed_point, the Inputs and corresponding Outputs, and convergence values (which are computed under the "ConvergenceMetric").
   The list will also include a "Finish" statement describing why it has finished. This is often going to be due to either MaxIter or ConvergenceMetricThreshold being
   reached. It may also terminate due to an error in generating a new input guess or using the function with that guess. If this occurs the function will terminate early
   and the "Finish" statement will describe the issue. In this event there will also be additional objects returned in the list "NewInputVector" and possibly
   "NewOutputVector" that are useful in debugging the issue.
### Examples
    # For the simplest possible example we can seek the fixed point of the cos function with a scalar.
    Inputs = 0.3
    Func(x) = cos(x)
    A = fixed_point(Func, Inputs; Algorithm = :Aitken, Dampening = 0.5)
    B = fixed_point(Func, Inputs; Algorithm = :Anderson, Dampening = 1.0)

    # For this next one the ConvergenceMetricThreshold is negative so the algorithm
    # will keep running until MaxIter is met.
    C = fixed_point(Func, Inputs; Algorithm = :Simple, MaxIter = 4, ConvergenceMetricThreshold = -1.0)
    # But we can continue solving for this fixed point but now switching to the Newton Algorithm.
    D = fixed_point(Func, C[:Inputs], C[:Outputs]; Algorithm = :Newton)

    # We can also find a 4 dimensional fixed point vector of this function.
    Inputs = [0.3, 98, 0, pi]
    E = fixed_point(Func, Inputs; Algorithm = :Anderson)
    F = fixed_point(Func, Inputs; Algorithm = :Anderson, MaxM = 4, ReportingSigFig = 13)
"""
function fixed_point(func::Function, previous_FixedPointResults::FixedPointResults;
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = _default_convergence_metric,
                    ConvergenceMetricThreshold::Real = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0), Dampening_With_Input::Bool = false,
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false)
    Inputs = previous_FixedPointResults.Inputs_
    Outputs = previous_FixedPointResults.Outputs_
    side_products = previous_FixedPointResults.Other_Output_
    return fixed_point(func, Inputs; Outputs = Outputs, Algorithm = Algorithm, ConvergenceMetric = ConvergenceMetric, ConvergenceMetricThreshold = ConvergenceMetricThreshold,
                       MaxIter = MaxIter, MaxM = MaxM, ExtrapolationPeriod = ExtrapolationPeriod, Dampening = Dampening, Dampening_With_Input = Dampening_With_Input, PrintReports = PrintReports, ReportingSigFig = ReportingSigFig,
                       ReplaceInvalids = ReplaceInvalids, ConditionNumberThreshold = ConditionNumberThreshold, quiet_errors = quiet_errors, other_outputs = side_products)
end
function fixed_point(func::Function, Inputs::Array{T, 1};
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = _default_convergence_metric,
                    ConvergenceMetricThreshold::Real = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0), Dampening_With_Input::Bool = false,
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false) where T<:Number
    matrix_type = promote_type(T, Float64)
    Inputs2 = Array{matrix_type, 2}(undef, size(Inputs)[1], 1)
    Inputs2[:,1] = convert.(matrix_type, Inputs)
    return fixed_point(func, Inputs2; Algorithm = Algorithm, ConvergenceMetric = ConvergenceMetric, ConvergenceMetricThreshold = ConvergenceMetricThreshold,
                       MaxIter = MaxIter, MaxM = MaxM, ExtrapolationPeriod = ExtrapolationPeriod, Dampening = Dampening, Dampening_With_Input = Dampening_With_Input, PrintReports = PrintReports, ReportingSigFig = ReportingSigFig,
                       ReplaceInvalids = ReplaceInvalids, ConditionNumberThreshold = ConditionNumberThreshold, quiet_errors = quiet_errors)
end
function fixed_point(func::Function, Inputs::Number;
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = _default_convergence_metric,
                    ConvergenceMetricThreshold::Real = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0), Dampening_With_Input::Bool = false,
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false)
    matrix_type = promote_type(typeof(Inputs), Float64)
    Inputs2 = Array{matrix_type, 2}(undef,1,1)
    Inputs2[1,1] = convert(matrix_type, Inputs)
    return fixed_point(func, Inputs2; Algorithm = Algorithm, ConvergenceMetric = ConvergenceMetric, ConvergenceMetricThreshold = ConvergenceMetricThreshold,
                       MaxIter = MaxIter, MaxM = MaxM, ExtrapolationPeriod = ExtrapolationPeriod, Dampening = Dampening, Dampening_With_Input = Dampening_With_Input, PrintReports = PrintReports, ReportingSigFig = ReportingSigFig,
                       ReplaceInvalids = ReplaceInvalids, ConditionNumberThreshold = ConditionNumberThreshold, quiet_errors = quiet_errors)
end
function fixed_point(func::Function, Inputs::Array{T, 2}; Outputs::Array{S,2} = Array{T,2}(undef,size(Inputs)[1],0),
                    Algorithm::Symbol = :Anderson,  ConvergenceMetric::Function  = _default_convergence_metric,
                    ConvergenceMetricThreshold::Real = 1e-10, MaxIter::Integer = Integer(1000), MaxM::Integer = Integer(10), ExtrapolationPeriod::Integer = Integer(7), Dampening::Real = AbstractFloat(1.0), Dampening_With_Input::Bool = false,
                    PrintReports::Bool = false, ReportingSigFig::Integer = Integer(10), ReplaceInvalids::Symbol = :NoAction, ConditionNumberThreshold::Real = 1e3, quiet_errors::Bool = false, other_outputs::Union{Missing,NamedTuple} = missing) where {T<:Number,S<:Number}
    # This code first tests if the input point is a fixed point. Then if it is not a while loop runs to try to find a fixed point.
    if (ConditionNumberThreshold < 1) error("ConditionNumberThreshold must be at least 1.")  end
    SimpleStartIndex = Integer(size(Outputs)[2])
    if isempty(Outputs)
        if size(Inputs)[2] > 1
            etype = eltype(Inputs)
            @warn("If you do not give outputs to the function then you can only give one vector of inputs (in a 2d array) to the fixed_pointFunction. So for a function that takes an N dimensional array you should input an Array{$etype}(N,1) array. As you have input an array of size Array{$etype}(N,k) with k > 1 we have discarded everything but the last column to turn it into an Array{$etype}(N,1) array.")
            Inputs = Inputs[:,size(Inputs)[2]]
            Inputs = reshape(Inputs, length(Inputs), 1)
        end
    else
        if size(Inputs) != size(Outputs)
            etype = eltype(Inputs)
            @warn("If you input a matrix of outputs as well as a matrix of inputs then inputs and outputs must be the same shape. As they differ in this case the last column of the inputs matrix has been taken as the starting point and everything else discarded for inputs of element type $etype.")
            Inputs  = Inputs[:,size(Inputs)[2]]
            Inputs = reshape(Inputs, length(Inputs), 1)
            Outputs = Array{T,2}(undef,size(Inputs)[1],0)
            SimpleStartIndex = Integer(1)
        end
    end
    LengthOfArray = size(Inputs)[1]
    output_type = promote_type(T,eltype(Outputs))
    final_other_output = other_outputs
    # Do an initial run if no runs have been done:
    if isempty(Outputs)
        ExecutedFunction = execute_function_safely(func, Inputs[:,1]; quiet_errors = quiet_errors)
        final_other_output = ExecutedFunction.Other_Output_
        if ExecutedFunction.Error_ != :NoError
            return FixedPointResults(Inputs, Outputs, :InvalidInputOrOutputOfIteration; FailedEvaluation_ = ExecutedFunction, Other_Output = final_other_output)
        end
        output_type = promote_type(typeof(Inputs[1]), typeof(ExecutedFunction.Output_[1]))
        converted_outputs = convert.(Ref(output_type), ExecutedFunction.Output_)
        Outputs = hcat(Outputs, converted_outputs)
        Inputs = convert.(Ref(output_type), Inputs)
    else
        # This ensures that MaxIter refers to max iter excluding any previous passed in results
        MaxIter = MaxIter + size(Outputs)[2]
        # This is to take into account previously passed in simple iterations (without jumps).
        SimpleStartIndex = SimpleStartIndex - (size(put_together_without_jumps(Inputs, Outputs))[2])
    end
    # First running through the last column of Inputs to test if we already have a fixed point.
    iter = Integer(size(Outputs)[2])
    first_convergence = float(ConvergenceMetric(Inputs[:,1], Outputs[:,1]))
    convergence_type = typeof(first_convergence)
    ConvergenceVector = Vector{convergence_type}(undef, iter)
    ConvergenceVector[1] = first_convergence
    for i in 2:iter
        ConvergenceVector[i] = float(ConvergenceMetric(Inputs[:,i], Outputs[:,i]))
    end
    if ConvergenceVector[iter] < ConvergenceMetricThreshold
        if (PrintReports)
            println("The last column of Inputs matrix is already a fixed point under input convergence metric and convergence threshold")
        end
        return FixedPointResults(Inputs, Outputs, :ReachedConvergenceThreshold; ConvergenceVector_ = vec(ConvergenceVector), Other_Output = final_other_output)
    end
    # Printing a report for initial convergence
    Convergence = ConvergenceVector[iter]
    if (PrintReports)
        println("                                          Algorithm: ", lpad(Algorithm, 8)   , ". Iteration: ", lpad(iter, 5),". Convergence: ", lpad(round(Convergence, sigdigits=ReportingSigFig),ReportingSigFig+4), ". Time: ", now())
    end
    iter = iter + 1
    sizehint!(ConvergenceVector, MaxIter)
    while (Convergence > ConvergenceMetricThreshold) & (iter <= MaxIter)
        # Generating new input and output.
        NewInputFunctionReturn = fixed_point_new_input(Inputs, Outputs, Algorithm; MaxM = MaxM,
                                     SimpleStartIndex = SimpleStartIndex,ExtrapolationPeriod = ExtrapolationPeriod,
                                     Dampening = Dampening, Dampening_With_Input = Dampening_With_Input, ConditionNumberThreshold = ConditionNumberThreshold,
                                     PrintReports = PrintReports, ReplaceInvalids = ReplaceInvalids)
        if PrintReports & (Algorithm != :Anderson)
            print(lpad("",42))
        end
        ExecutedFunction = execute_function_safely(func, NewInputFunctionReturn; type_check = true, quiet_errors = quiet_errors)
        if ExecutedFunction.Error_ != :NoError
            return FixedPointResults(Inputs, Outputs, :InvalidInputOrOutputOfIteration; ConvergenceVector_  = vec(ConvergenceVector), FailedEvaluation_ = ExecutedFunction, Other_Output = ExecutedFunction.Other_Output_)
        end
        final_other_output = ExecutedFunction.Other_Output_
        Inputs  = hcat(Inputs, ExecutedFunction.Input_)
        Outputs = hcat(Outputs, convert(Array{output_type,1}, ExecutedFunction.Output_))
        # Checking and recording convergence
    Convergence = float(ConvergenceMetric(ExecutedFunction.Input_, ExecutedFunction.Output_))
    push!(ConvergenceVector, Convergence)
        # Output of report and going to next iteration.
        if (PrintReports) println("Algorithm: ", lpad(Algorithm,8)   , ". Iteration: ", lpad(iter,5), ". Convergence: ", lpad(round(Convergence, sigdigits=ReportingSigFig),ReportingSigFig+4), ". Time: ", now()) end
        iter  = iter + 1
    end
    Finish = (Convergence < ConvergenceMetricThreshold) ? :ReachedConvergenceThreshold  : :ReachedMaxIter
    return FixedPointResults(Inputs, Outputs, Finish; ConvergenceVector_  = vec(ConvergenceVector),  Other_Output = final_other_output)
end

"""
    fixed_point_new_input(Inputs::AbstractArray{T,2}, Outputs::AbstractArray{T,2}, Algorithm::Symbol = :Anderson;
                               MaxM::Integer = 10, SimpleStartIndex::Integer = 1, ExtrapolationPeriod::Integer = 1, Dampening::S = AbstractFloat(1), Dampening_With_Input::Bool = false,
                               ConditionNumberThreshold::R = AbstractFloat(1000), PrintReports::Bool = false, ReplaceInvalids::InvalidReplacement = :NoAction) where R<:Real where S<:Real where T<:Number

This function takes the previous inputs and outputs from the fixed_point function and determines what vector to try next in seeking a fixed point.
### Inputs
* `Inputs` - This is an N x A matrix of previous inputs for which corresponding outputs are available. In this case N is the dimensionality of the fixed point vector that is being sought (Hence each column is a matrix that is input to the "Function") and A is the number of previous Inputs/Outputs that are being provided to the fixed point.
* `Outputs` - This is a matrix of Function values for the each column of the `Inputs` matrix.
* `Algorithm` - This is the fixed point Algorithm to be used. It can be "Anderson", "Simple", "Aitken", "Newton", "MPE", "RRE", "VEA", "SEA".
* `MaxM` - This is the number of saved iterates that are used in the Anderson algorithm. This has no role if another Algorithm is used.
* `SimpleStartIndex` - This is the index for what column in the input/output matrices did the algorithm start doing simple iterates without jumps. This is used for all Algorithms except the simple and Anderson Algorithms where it has no effect.
* `ExtrapolationPeriod` - This is the number of simple iterates to perform before extrapolating. This is used for the MPE, RRE, VEA and SEA Algorithms and has no effect if another Algorithm is chosen.
* `Dampening` - This is the dampening parameter. By default it is 1 which means no dampening takes place. It can also be less than 1 (indicating dampening) or more than 1 (indicating extrapolation).
* `Dampening_With_Input` - This is a boolean that indicates whether the dampening parameter should be multiplied by the input (if true) or the output of the most recent iterate. Note that for the :Simple algorithm the proposal is the output of the most recent iterate, so dampening is always done with the input (dampening with the output would have no effect).
* `ConditionNumberThreshold` - This is what threshold should be chosen to drop previous iterates if the matrix is ill conditioned. Only used in Anderson acceleration.
* `PrintReports` - This is a boolean describing whether to print ongoing ConvergenceMetric values for each iterate.
### Returns
 * A `Vector` of the next guess for the fixed point.
### Examples
    FPFunction = function(x){c(0.5*sqrt(abs(x[1] + x[2])), 1.5*x[1] + 0.5*x[2])}
    A = fixed_point( Function = FPFunction, Inputs = [0.3,900], MaxIter = 6, Algorithm = :Simple)
    NewGuessAnderson = fixed_point_new_input(A[:Inputs], A[:Outputs], Algorithm = :Anderson)
    NewGuessVEA = fixed_point_new_input(A[:Inputs], A[:Outputs], Algorithm = :VEA)
    NewGuessMPE = fixed_point_new_input(A[:Inputs], A[:Outputs], Algorithm = :MPE)
    NewGuessAitken = fixed_point_new_input(A[:Inputs], A[:Outputs], Algorithm = :Aitken)
"""
function fixed_point_new_input(Inputs::AbstractArray{T,2}, Outputs::AbstractArray{T,2}, Algorithm::Symbol = :Anderson;
                               MaxM::Integer = 10, SimpleStartIndex::Integer = 1, ExtrapolationPeriod::Integer = 1, Dampening::S = AbstractFloat(1), Dampening_With_Input::Bool = false,
                               ConditionNumberThreshold::R = AbstractFloat(1000), PrintReports::Bool = false, ReplaceInvalids::Symbol = :NoAction) where R<:Real where S<:Real where T<:Number
    CompletedIters = size(Outputs)[2]
    simple_iterate = Outputs[:,CompletedIters]
    proposed_input = simple_iterate
    if Algorithm == :Simple
         # proposed_input already set to simple_iterate
    elseif Algorithm == :Anderson
        if CompletedIters < 2
            if (PrintReports) print("                           Used:",  lpad(0, 3)," lags. ") end
        else
            VectorLength   = size(Outputs)[1]
            M = min(MaxM-1,CompletedIters-1,VectorLength)

            recent_Outputs  = Outputs[:, (CompletedIters-M):CompletedIters]
            recent_Inputs   = Inputs[ :, (CompletedIters-M):CompletedIters]
            Resid           = recent_Outputs .-  recent_Inputs
            DeltaOutputs    = recent_Outputs[:,2:(M+1)] .- recent_Outputs[:,1:M]
            DeltaResids     = Resid[:,2:(M+1)]   .- Resid[:,1:M]
            LastResid       = Resid[:,M+1]
            LastOutput      = recent_Outputs[:,M+1]
            coeff_nan = oftype(zero(eltype(DeltaOutputs)), NaN)
            Coeffs          = Vector{eltype(DeltaOutputs)}(undef, size(DeltaOutputs)[2])
            fill!(Coeffs, coeff_nan)
            ConditionNumber = NaN
            while any(isnan, Coeffs)
                if isempty(DeltaResids)
                    # This happens if there is convergence by constant increments and thus the
                    #  most recent DeltaResids is all zeros. So we end up dropping all DeltaResids and get an error here.
                    break
                end
                ConditionNumber = cond(DeltaResids)
                if ConditionNumber > ConditionNumberThreshold
                    M = M-1
                    if M < 1
                        Coeffs = Vector{eltype(DeltaOutputs)}(undef, 0)
                        break
                    end
                    DeltaOutputs= DeltaOutputs[:, 2:(M+1)]
                    DeltaResids = DeltaResids[ :, 2:(M+1)]
                    coeff_nan = oftype(zero(eltype(DeltaOutputs)), NaN)
                    Coeffs      = Vector{eltype(DeltaOutputs)}(undef, size(DeltaOutputs)[2])
                    fill!(Coeffs, coeff_nan)
                    continue
                end
                Coeffs = DeltaResids \ LastResid
                if any(isnan, Coeffs)
                    M = M-1
                    if (M < 1.5)
                        # This happens occasionally in test cases where the iteration is very close to a fixed point.
                        if (PrintReports) print("                          Used:",  lpad(0, 3)," lags. ") end
                        break
                    end
                    DeltaOutputs = DeltaOutputs[:, 2:(M+1)]
                    DeltaResids  = DeltaResids[ :, 2:(M+1)]
                    coeff_nan = oftype(zero(eltype(DeltaOutputs)), NaN)
                    Coeffs      = Vector{eltype(DeltaOutputs)}(undef, size(DeltaOutputs)[2])
                    fill!(Coeffs, coeff_nan)
                end
            end
            if isempty(Coeffs)
                if (PrintReports) print("Condition number is ", lpad("NaN", 5),". Used:",  lpad(0, 3)," lags. ") end
                nan_val = oftype(zero(eltype(simple_iterate)), NaN)
                proposed_input = fill(nan_val, length(simple_iterate))
            else
                if (PrintReports) print("Condition number is ", lpad(round(ConditionNumber, sigdigits = 2), 5),". Used:",  lpad(M+1, 3)," lags. ") end
                proposed_input = LastOutput .- (Dampening .* vec(DeltaOutputs * Coeffs))
            end
        end
    elseif Algorithm == :Aitken
        if ((CompletedIters + SimpleStartIndex) % 3) == 0
            # If we are in 3rd, 6th, 9th, 12th iterate from when we started Acceleration then we want to do a jumped Iterate,
            # First we extract the guess that started this run of 3 iterates (x), the Function applied to it (fx) and the function applied to that (ffx)
            x = Inputs[: ,(CompletedIters -1)]
            fx = Outputs[:,(CompletedIters -1)]
            ffx = Outputs[:,CompletedIters]
            # Now using the appropriate formula to make a new guess. Note that if a vector is input here it is used elementwise.
            proposed_input = x .- ((fx .- x).^2 ./ (ffx .- 2 .* fx .+ x))
        else
            # We just do a simple iterate. We do an attempt with the latest iterate.
            proposed_input = simple_iterate
        end
    elseif Algorithm == :Newton
        if ((CompletedIters + SimpleStartIndex) % 2 == 1) & (CompletedIters > 1)
            # If we are in 3rd, 6th, 9th, 12th iterate from when we started Newton Acceleration then we want to do a Newton Iterate,
            # First we extract the guess that started this run of 3 iterates (x), the Function applied to it (fx) and the function applied to that (ffx)
            xk1  = Inputs[ :,(CompletedIters-1)]
            fxk1 = Outputs[:,(CompletedIters-1)]
            gxk1 = fxk1 .- xk1
            xk   = Inputs[ :,CompletedIters]
            fxk  = Outputs[:,CompletedIters]
            gxk  = fxk .- xk
            #ffx = Outputs[,CompletedIters ]
            # Now using the appropriate formula to make a new guess. Note that if a vector is input here it is used elementwise.
            derivative = (gxk.-gxk1)./(xk .- xk1)
            proposed_input   = xk .- (gxk./derivative)
        else
            # We just do a simple iterate.
            proposed_input = simple_iterate
        end
    elseif (Algorithm == :MPE) | (Algorithm == :RRE)
        SimpleIteratesMatrix = put_together_without_jumps(Inputs, Outputs)
        if (size(SimpleIteratesMatrix)[2] % ExtrapolationPeriod == 0)
            proposed_input = PolynomialExtrapolation(SimpleIteratesMatrix,Algorithm)
        else
            # We just do a simple iterate.
            proposed_input = simple_iterate
        end
    elseif (Algorithm == :VEA) | (Algorithm == :SEA)
        SimpleIteratesMatrix = put_together_without_jumps(Inputs, Outputs)
        if (size(SimpleIteratesMatrix)[2] % ExtrapolationPeriod) == 0
            proposed_input = EpsilonExtrapolation(SimpleIteratesMatrix, Algorithm)
        else
            # We just do a simple iterate.
            proposed_input = simple_iterate
        end
    else
        error("The algorithm you tried to input is not valid. Choose from :Simple, :Anderson, :Aitken, :Newton, :MPE, :RRE, :VEA or :SEA. Note capitalisation must match.")
    end
    # Now the replacement strategies
    if any(v -> isnan(v) || ismissing(v) || isinf(v), proposed_input)
        if ReplaceInvalids == :ReplaceElements
            for i in eachindex(proposed_input)
                if isnan(proposed_input[i]) || ismissing(proposed_input[i]) || isinf(proposed_input[i])
                    proposed_input[i] = simple_iterate[i]
                end
            end
        elseif ReplaceInvalids == :ReplaceVector
            proposed_input = simple_iterate
        end
    end
    # Guard against an absorbing no-op. If the Anderson system has collapsed, the
    # proposal can coincide with the most recent input, in which case dampening with
    # the input makes the update the identity and the solver freezes at a point that
    # is not a fixed point (burning every remaining iterate). A proposal that moves
    # less than a hundredth of the outstanding residual carries no useful information,
    # so we fall back to the simple iterate for that step. The test is relative to the
    # residual, so it cannot fire once an actual fixed point has been reached.
    if (Algorithm == :Anderson) & Dampening_With_Input
        last_input = Inputs[:,end]
        residual   = norm(simple_iterate .- last_input)
        if norm(proposed_input .- last_input) <= 1e-2 * residual
            proposed_input = simple_iterate
        end
    end
    if isone(Dampening)
        return proposed_input
    end
    # For :Simple the proposal is the simple iterate itself, so dampening towards it
    # would be the identity. The previous input is the only meaningful anchor there.
    dampen_with_input = Dampening_With_Input | (Algorithm == :Simple)
    return @. (Dampening * proposed_input) + ((1-Dampening) * (dampen_with_input ? Inputs[:,end] : simple_iterate))
end

"""
This function performs Minimal Polynomial extrapolation (MPE) or Reduced Rank Extrapolation (RRE) given a matrix of previous iterates of the function.
### Inputs
 * `Iterates` - A matrix of inputs and outputs excluding jumps. Can be pieced together from Inputs and Outputs matrices of the fixed_point function using the put_together_without_jumps function
 * `Algorithm` - The Algorithm for polynomial extrapolation. Should be either "MPE" for minimal polynomial extrapolation or "RRE" for reduced rank extrapolation.
### Returns
 * A `Vector` containing the extrapolated vector.
"""
function PolynomialExtrapolation(Iterates::AbstractArray{R,2}, Algorithm::Symbol) where R<:Number
    if (Algorithm == :MPE)
        TotalColumnsOfIterates = size(Iterates)[2]
        OldDifferences         = Iterates[:,2:(TotalColumnsOfIterates-1)] .- Iterates[:,1:(TotalColumnsOfIterates-2)]
        LastDifference         = Iterates[:,TotalColumnsOfIterates]       .- Iterates[:,(TotalColumnsOfIterates-1)]
        InverseOldDifferences  = pinv(OldDifferences)
        cVector                = -InverseOldDifferences * LastDifference
        cVector                = vcat(cVector,1)
        sumVec                 = sum(cVector)
        return (Iterates[:,2:TotalColumnsOfIterates] * cVector) ./ sumVec
    elseif (Algorithm == :RRE)
        TotalColumnsOfIterates   = size(Iterates)[2]
        FirstColumn              = Iterates[:,1]
        Differences              = Iterates[:,2:(TotalColumnsOfIterates)]      - Iterates[:,1:(TotalColumnsOfIterates-1)]
        SecondDifferences        = Differences[:,2:(TotalColumnsOfIterates-1)] - Differences[:,1:(TotalColumnsOfIterates-2)]
        FirstDifference          = Differences[:,1]
        Differences              = Differences[:,1:(TotalColumnsOfIterates-2)]
        InverseSecondDifferences = pinv(SecondDifferences)
        return FirstColumn - ((Differences * InverseSecondDifferences) * FirstDifference)
    else
        error("Invalid Algorithm input. PolynomialExtrapolation function can only take Algorithm as :MPE or :RRE.")
    end
end

"""
This is a helper function for EpsilonExtrapolation
### Inputs
 * `Iterates` - A matrix representing different iterates with one iterate per column. Can be pieced together from Inputs and Outputs matrices of the fixed_point function using the put_together_without_jumps function
 * `Algorithm` - Algorithm for epsilon extrapolation. Should be either "VEA" for the vector extrapolation algorithm or "SEA" for the scalar epsilon algorithm.
### Returns
 *  A `Vector` with the extrapolated vector.
"""
function EpsilonExtrapolation(Iterates::AbstractArray{R,2}, Algorithm::Symbol) where R<:Number
    # The function cannot do anything to a one column input so will return input unchanged.
    if (size(Iterates)[2] == 1) return Iterates end
    if (size(Iterates)[2] % 2 == 0) Iterates = Iterates[:,2:size(Iterates)[2]] end
    if (!(Algorithm in [:VEA, :SEA])) error("Invalid Algorithm input. EpsilonExtrapolation function can only take Algorithm as VEA or SEA") end
    Mat = Iterates
    RowsOfMatrix    = size(Mat)[1]
    TotalColumnsOfMatrix = size(Mat)[2]
    PreviousMatrix = zeros(eltype(Mat), RowsOfMatrix,(TotalColumnsOfMatrix-1))
    for MatrixColumn in reverse(2:TotalColumnsOfMatrix)
        DiffMatrix = Mat[:,2:MatrixColumn] .- Mat[:,1:(MatrixColumn-1)]
        NewMatrix = PreviousMatrix + EpsilonExtrapolationVectorOfInverses(DiffMatrix, Algorithm)
        PreviousMatrix = Mat[:,2:(MatrixColumn-1)]
        Mat = NewMatrix
    end
    # The function can get NAs from the inversion (ie if differenceMatrix contains a zero
    # for SEA then there is division by zero). To avert this we try with 2 less columns.
    if (any(isnan.(Mat)) | any(ismissing.(Mat)))
        Mat = EpsilonExtrapolation(Iterates[:,3:size(Iterates)[2]],Algorithm)
    end
    return Mat[:,1]
end

"""
This is a helper function for EpsilonExtrapolation
### Inputs
 * `DifferenceMatrix` - The matrix of the differences in elements to be inverted.
 * `Algorithm` - SEA or VEA.
### Returns
 * A `Vector` of the result of inverting each (column) vector in a mmatrix.
"""
function EpsilonExtrapolationVectorOfInverses(DifferenceMatrix::AbstractArray{T,2}, Algorithm::Symbol) where T<:Number
    if (size(DifferenceMatrix)[1] == 1) | (Algorithm == :SEA)
        return 1 ./ DifferenceMatrix
    else
        invs = transpose(pinv(DifferenceMatrix[:,1]))
        if size(DifferenceMatrix)[2] < 2 return invs end
        for i in 2:size(DifferenceMatrix)[2]
            invs = hcat(invs, transpose(pinv(DifferenceMatrix[:,i])))
        end
        return invs
    end
end

"""
This function takes the previous inputs and outputs and assembles a matrix with both excluding jumps.
### Inputs
 * `Inputs` - This is an N x A matrix of previous inputs for which corresponding outputs are available. In this case N is the dimensionality of the fixed point vector that is being sought (and each column is a matrix that is input to the "Function") and A is the number of previous Inputs/Outputs that are being provided to the fixed point.
 * `Outputs` This is a matrix of "Function" values for each column of the "Inputs" matrix.
 * `AgreementThreshold` - A parameter for determining when a column in Inputs and a column in Outputs match. They are deemed to match if the sum of the absolute values of the difference in the columns is less than AgreementThreshold.
### Returns
 * A matrix of inputs and outputs excluding jumps.
"""
function put_together_without_jumps(Inputs::AbstractArray{T,2}, Outputs::AbstractArray{T,2}, AgreementThreshold::Float64 = 1e-10) where T<:Number
  if (any(size(Inputs) != size(Outputs))) error("Inputs and Outputs matrices are not comformable.") end
  size_of_dims = size(Inputs)

  if (size_of_dims[2] == 1) return(hcat(Inputs, Outputs)) end
  Difference = (Inputs[:,2:(size_of_dims[2])] .- Outputs[:,1:(size_of_dims[2]-1)])
  Sum_Of_Differences = sum(Difference, dims = 1)[1,:]
  Agreements = abs.(Sum_Of_Differences) .< AgreementThreshold
  if (all(Agreements))
      return hcat(Inputs[:,1:(size_of_dims[2])], Outputs[:, size_of_dims[2]])
  else
      LocationsOfBreaks = findall(Agreements .== false)
      LastBreak = LocationsOfBreaks[length(LocationsOfBreaks)]
      return hcat(Inputs[:,(LastBreak+1):(size_of_dims[2])] , Outputs[:, size_of_dims[2]])
  end
end
