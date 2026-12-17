function Ps = theory_ser(type, M, EsN0)
% THEORY_SER  SER approximations from the project handout (EsN0 linear).
%   M-PSK: Ps ~ 2 Q( sqrt(2 Es/N0) sin(pi/M) )
%   M-QAM: Ps ~ 4 (1 - 1/sqrt(M)) Q( sqrt(3 Es / ((M-1) N0)) )
% Both are nearest-neighbour (union-bound type) approximations; they
% become very accurate once the SER is below about 1e-2.

Q = @(x) 0.5*erfc(x/sqrt(2));
switch lower(type)
    case 'psk'
        Ps = 2*Q(sqrt(2*EsN0)*sin(pi/M));
    case 'qam'
        Ps = 4*(1 - 1/sqrt(M)) * Q(sqrt(3*EsN0/(M - 1)));
end
Ps = min(Ps, 1);
end
