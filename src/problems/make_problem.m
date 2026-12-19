function problem = make_problem(caseSpec,cfg)
%MAKE_PROBLEM Builds one of the three spatial problems from its case identifier.
% The examples share the time discretization and preconditioner interface; operators, domains, and data differ.

switch caseSpec.problem_kind
    case 'M0_basic_wave'
        problem = make_problem_motivation(caseSpec.N,caseSpec.Nt,caseSpec.alpha,cfg);
    case 'E1_regular_constant'
        problem = make_problem_example1(caseSpec.N,caseSpec.Nt,caseSpec.alpha,cfg);
    case 'E2_lprism_impulse'
        problem = make_problem_example2(caseSpec.N,caseSpec.Nt,caseSpec.alpha,cfg);
    case 'E3_variable_medium'
        problem = make_problem_example3(caseSpec.N,caseSpec.Nt,caseSpec.alpha,caseSpec);
    otherwise
        error('TTAMEN:ProblemKind','Unknown three-dimensional numerical example: %s.',caseSpec.problem_kind);
end
end
