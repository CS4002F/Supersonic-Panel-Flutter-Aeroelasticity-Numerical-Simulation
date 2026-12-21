function superpaf_fem();
%==================================================================================%
%                                                                                  %
%        Time-marching solution of the SUPERsonic PAnel Flutter problem            %
%                              FINITE ELEMENT METHOD                               %
%        --------------------------------------------------------------            %
%                                                                                  %
%   structure    : Flat plate 1D, circular bending, "2-point" bending element      %
%   aerodynamics : 1st order piston theory (valid for M>1.6)                       %
%   time-marching: newmark's constant average acceleration method                  %
%   boundaries   : simply supported at both ends[2]                                %
%                : or clamped flat plate[1,3]                                      %
%                                                                                  %
%   status       : free vibration problem: [ok]                                    %
%                : with aerodynamics loads: unable to find the correct             %
%                  critical Mach number for case 2 (debug in progress ...)         %
%                                                                                  %
%   reference    : [1] Blom PhD Thesis, EPFL, 1998                                 %
%                : [2] A-S. Monrouval, PhD INSA Rouen, 16 Feb. 2006   %
%                : [3] S. Piperno, IJNMF, 25:1207-1226(1997)                       %
%                                                                                  %
%   todo-list    : compute the FFT at x=0.35                                       %
%                : compute the eigenvalues and the mode shape of the free vibration%
%                : compute the aeroelastic eigenvalues and mode shapes             %
%                                                                                  %
%   version      : 0.1a                                                            %
%   released     : 14 dec 2009 (angela.vincenti@upmc.fr)                    %
%                                                                                  %
%==================================================================================%
   clear  all
   close all
  
   format long
 
%  numerical parameters
%  --------------------
%  FEM and STRUCTURE
   % Ne          = 2;           % number of elements
   %panel_model = 2;            % select the aeroelastic model

   Ne          = 16; %convergence study : 2, 4, 8, 16, 32, 64
%  panel_model = 1; % appuis simples (2 = encastre)
   Ne_ref = Ne ;
   panel_models = [1 2] ; % les deux cas
   Ne_list = unique([2 4 8 16 32 64 Ne_ref]) ;

%  TIME INTEGRATION
   % ntime       = 40000 ;       % number of time steps
   % dt          = 4.E-6;        % size of the time step
   Tfinal      = 0.32 ;
   dt          = 4.E-6 ;
   ntime       = round(Tfinal/dt) ;

%  GRAPHIC OPTIONS
   nshow       = 1.E3 ;         % 
   NpptPlot    = 50 ;          % number of points in the plots of modes/deformed shapes 

% Save figures
%  output_dir = fullfile(fileparts(mfilename('fullpath')),'figures') ;
   output_dir = fileparts(mfilename('fullpath')) ; % same folders as the LaTeX
   if ~exist(output_dir,'dir'), mkdir(output_dir) ; end
   old_visibility = get(groot,'DefaultFigureVisible') ;
   set(groot,'DefaultFigureVisible','off') ;
   restore_visibility = onCleanup(@() set(groot,'DefaultFigureVisible',old_visibility)) ;

% Run the two configurations and recover the convergence results
   % Parametric study (reference mesh only)
   Pressure_list = [13000 25714] ;
   Mach_param = 1.6:0.001:5 ;
   Sigma_param = NaN(numel(Mach_param),2,2) ;

   for panel_model = panel_models
      if panel_model == 1
         case_name = 'simply_supported' ;
      else
         case_name = 'clamped' ;
      end
      case_dir = fullfile(output_dir,case_name) ;
      if ~exist(case_dir,'dir'), mkdir(case_dir) ; end

      f1_conv = NaN(numel(Ne_list),1) ;
      f2_conv = NaN(numel(Ne_list),1) ;
      Mach_conv = NaN(numel(Ne_list),1) ;

      for imesh = 1:numel(Ne_list)
         Ne = Ne_list(imesh) ;
         fprintf('\n%s : Ne = %d\n',case_name,Ne) ;

 
%  --------------------------------------------------------------------------
%                                                                           !
%  AEROELASTIC MODEL #1: simply supported panel[2]                          !
%                                                                           !
%  --------------------------------------------------------------------------
   if panel_model == 1
%
%     fluid properties
      gam     = 1.4;
      rho_inf = 0.4;         % freestream density         [kg/m3]
      prs_inf = 13000;       % freestream pressure        [Pa]
      a_inf   = sqrt(gam*prs_inf/rho_inf);   %            [m/s]
      M_inf   = 2.1;                         %            [-]
      u_inf   = M_inf*a_inf;                 %            [m/s]
 
%     material properties of the plate
      rho_s   = 2710;        % density                    [kg/m3]
      nu      = 0.3;         % poisson coefficient        [-]
      length  = 0.5;         % length                     [m]
      thick   = 1.35*1.E-3;  % thickness                  [m]
      E       = 7.728*1.E10; % Young modulus              [N/m2]
      amp_init= 0.01;        % Initial maximum amplitude  [m]
%  
      D       = E*thick^3/12/(1-nu^2);
      m       = rho_s*thick;
      ms      = m;
      alpha   = rho_inf*u_inf^2/sqrt(M_inf^2-1.);
      beta    = rho_inf*u_inf*(M_inf^2-2.)/(M_inf^2-1.)^(3/2);
   end 
 
 
%  --------------------------------------------
%  AEROELASTIC MODEL #2: clamped panel[1,3]   !
%                                             !
%  Comment: the corresponding flutter         !
%  conditions are obtained for M_inf ~ 2.25   !
%  --------------------------------------------
   if panel_model == 2
%
%     fluid properties
      gam     = 1.4;
      rho_inf = 0.4;         % freestream density         [kg/m3]
      prs_inf = 25714;       % freestream pressure        [Pa]
      a_inf   = sqrt(gam*prs_inf/rho_inf);   %            [m/s]
%     M_inf   = 1.4;                         %            [-]
      M_inf   = 1.6;                         %            [-]
      u_inf   = M_inf*a_inf;                 %            [m/s]
 
%     material properties of the plate
      rho_s   = 2710;        % density                    [kg/m3]
      nu      = 0.3;         % poisson coefficient        [-]
      length  = 0.5;         % length                     [m]
      thick   = 1.35*1.E-3; % thickness                  [m]
      E       = 7.728*1.E10; % Young modulus              [N/m2]
      d       = 1.;          % width of the plate         [m] 
      amp_init= 0.01;        % Initial maximum amplitude  [m]
%  
      D       = E*thick^3/12/(1-nu^2);
      ms       = rho_s*thick*d;
      alpha   = rho_inf*u_inf^2/sqrt(M_inf^2-1.);
      beta    = rho_inf*u_inf*(M_inf^2-2.)/(M_inf^2-1.)^(3/2); 
   end


%  Start the program
%  =================
% =========================================================================   
% MESH : definition
% =========================================================================   
% Length of one element 
   Le = length / Ne ;
% Total number of nodes
   Nn = Ne + 1 ;  
% Total number of d.d.l. (2-point Kirchhoff bending element : 2 ddl/node) 
   Nddl = 2*Nn ;
   
% Table of nodal coordinates (Nn lines x 2 columns)
% number of the node / x of the node
   Nds = zeros(Nn,2) ; 
   for i=1:Nn
      Nds(i,1) = i ;
      Nds(i,2) = (i-1)*Le ;
   end    

% Table of connectivity (Ne lines x 3 columns)
% number of element / node 1 / node 2
%   Connec = zeros(Ne,3) ;
%   for e=1:Ne
%      Connec(e,1) = e ;
%      Connec(e,2) = e ;
%      Connec(e,3) = e+1 ;
%   end

% =========================================================================   
% ELEMENTARY CONTRIBUTIONS TO MASS AND STIFFNESS 
% =========================================================================   
% See theoretical developments : 2-point Kirchhoff circular bending element
%  MASS MATRIX (elementary: square, symmetric, 4x4)
%  ===========
   coeff_Me = ms * Le / 420 ;
   Me = coeff_Me * [   156     (22*Le)      54       (-13*Le) ; 
                     (22*Le)  (4*Le^2)   (13*Le)    (-3*Le^2) ;
                       54     (13*Le)      156       (-22*Le) ;
                    (-13*Le) (-3*Le^2)   (-22*Le)    (4*Le^2)   ] ; 

%  STUFFNESS MATRIX (elementary: square, symmetric, 4x4)
%  ===========
   coeff_Ke = D / (Le^3) ;
   Ke = coeff_Ke * [   12     (6*Le)       -12       (6*Le) ; 
                     (6*Le)  (4*Le^2)   (-6*Le)    (2*Le^2) ;
                      -12     (-6*Le)      12       (-6*Le) ;
                     (6*Le)  (2*Le^2)   (-6*Le)    (4*Le^2)   ] ; 

%  AERODYNAMIC DAMPING MATRIX (elementary: square, symmetric, 4x4)
%  ===========
   Ade = (beta/ms) * Me ;

%  AEROELASTIC INFLUENCE MATRIX (elementary: square, non-symmetric, 4x4)
%  ===========
   coeff_Afe = alpha ;
   Afe = coeff_Afe * [   -1/2     Le/10       1/2     -Le/10   ; 
      -Le/10      0        Le/10  -(Le^2)/60 ;
      -1/2     -Le/10       1/2      Le/10   ;
      Le/10   (Le^2)/60   -Le/10      0       ] ; 
  
% =========================================================================
% ASSEMBLY : from the elementary contributions to the structure
% =========================================================================   
% STIFFNESS MATRIX of the structure [K] (square, symmetric, Nddl x Nddl)
% MASS MATRIX of the structure [M] (square, symmetric, Nddl x Nddl)
   K = zeros(Nddl,Nddl) ;
   M = zeros(Nddl,Nddl) ;

% AERODYNAMIC DAMPING MATRIX
   Ad = zeros(Nddl,Nddl) ;

% AEROELASTIC INFLUENCE MATRIX
   Af = zeros(Nddl,Nddl) ;
   
   for e=1:Ne
     % vector edc of index for the contribution of element "e" to the
     % global matrices [K] and [M]
      edc = [2*e-1, 2*e, 2*e+1, 2*e+2] ;
      
      K(edc,edc) = K(edc,edc) + Ke ; 
      M(edc,edc) = M(edc,edc) + Me ; 
      Ad(edc,edc) = Ad(edc,edc) + Ade ;
      Af(edc,edc) = Af(edc,edc) + Afe ;
   end

% =========================================================================
% =========================================================================
% FREE VIBRATIONS : [M]{} + [K]{U} = {0} with fixed boundary conditions
% =========================================================================
% BOUNDARY CONDITIONS : (1) simply supported ; (2) clamped-clamped
% =========================================================================   
% Case "simply supported"
  if panel_model == 1
    % index of fixed ddl within the global structural array {U} of nodal ddl  
      fixed_ddl = [1, Nddl-1] ;
    % index of free ddl within the global structural array {U} of nodal ddl  
      free_ddl = setdiff(1:Nddl, fixed_ddl) ;
    % total number of free ddl in the structure
      Nddl_red = Nddl-2 ;
  end
% Case "clamped-clamped"
  if panel_model == 2
    % index of fixed ddl within the global structural array {U} of nodal ddl  
      fixed_ddl = [1, 2, Nddl-1, Nddl] ;
    % index of free ddl within the global structural array {U} of nodal ddl  
      free_ddl = 3:Nddl-2 ;
    % total number of free ddl in the structure
      Nddl_red = Nddl-4 ;
  end

% REDUCED SYSTEM accounting for the given boundary conditions (this method
% is valid because imposed displacements are set to zero here!!!) :
% matrices [K_red] and [M_red]
   K_red = K(free_ddl,free_ddl) ;
   M_red = M(free_ddl,free_ddl) ;
% Reduced aerodynamic matrices
   Ad_red = Ad(free_ddl,free_ddl) ;
   Af_red = Af(free_ddl,free_ddl) ;
% AEROELASTIC STIFFNESS MATRIX
   Kstar = K_red + Af_red ;
%  K_red
%  Af_red
%  Kstar
 
  
% =========================================================================
% MODAL ANALYSIS  : solving the eigenvalue problem 
% =========================================================================   
%  Matrix of dynamic stiffness 
   DynStiff = M_red \ K_red ;
%  Search for eigenvalues and eigenvectors 
%  lambda = matrix of eigenvalues (omega ^ 2)
%  X = matrix of eigenvectors or modal matrix
   [X_red,lambda]= eig(DynStiff) ;

%  Matrix MatrOmega : modal matrix of the structure
   MatrOmega = sqrt(lambda) ;
   
% Extracting vector Omega of free pulsations (non sorted vector)  
   Omega=zeros(Nddl_red,1) ;
   for i=1:Nddl_red
       Omega(i) = MatrOmega(i,i) ;
   end 
  
%  Vector of natural frequencies Freq
   Freq = Omega/(2*pi) ;
   
% Mode 1 : frequency 'freq1', position 'pos1' and 
% associated eigenvector 'X1'
   [freq1,ind1] = min(Freq) ;
   X1_red = X_red(:,ind1) ;
% Mode 2 : frequency 'freq2' and position 'pos2'
   if ind1 == 1
       Freq_min1 = Freq(2:Nddl_red) ;
       X_red_min1 = X_red(:,2:Nddl_red);
   elseif ind1 == Nddl_red
       Freq_min1 = Freq(1:(ind1-1)) ;
       X_red_min1 = X_red(:,1:(ind1-1));
   else
       act_ind = [1:(ind1-1) (ind1+1):Nddl_red] ;
       Freq_min1 = Freq(act_ind) ;
       X_red_min1 = X_red(:,act_ind);
   end     
   [freq2,ind2] = min(Freq_min1) ;
   X2_red = X_red_min1(:,ind2) ; 

% Convergence in Ne : first two natural frequencies and flutter limit
   f1_conv(imesh) = freq1 ;
   f2_conv(imesh) = freq2 ;
   if Ne ~= Ne_ref
      Mach_conv(imesh) = modal_limit(M_red,K_red,Ad_red/beta, ...
                                    Af_red/alpha,rho_inf,a_inf) ;
      fprintf('Critical Mach number = %.6f\n',Mach_conv(imesh)) ;
      continue ;
   end


% Reconstructing the whole vectors of modes X1 and X2  
  X1 = zeros(Nddl,1) ;
  X2 = zeros(Nddl,1) ;
  
  X1(free_ddl) = X1_red ;
  X2(free_ddl) = X2_red ;
%   Ad= beta/ms*M
%   Ad_red = beta/ms*M_red
  
% % =========================================================================
% % =========================================================================
% % =========================================================================
% % POST-PROCESSING : plotting the modes n° 1 and 2
% % =========================================================================   
% % Values of the base functions Ni(x) along the element
% % Plot discretisation
   dx = Le / (NpptPlot - 1) ;
% % Vector of x coordinates of points to plot along one single element
   NePlot = NpptPlot ;
   xePlot = zeros(NpptPlot,1) ;
   for i=1:NpptPlot
       xePlot(i) = (i-1) * dx ;
   end
% % Vector of values of base functions Ni(x)
   N1 = zeros(NpptPlot,1) ;
   N2 = zeros(NpptPlot,1) ;
   N3 = zeros(NpptPlot,1) ;
   N4 = zeros(NpptPlot,1) ;
   for i=1:NpptPlot
       csi = (xePlot(i) / Le) ;
       N1(i) = 1 - 3*csi^2 + 2*csi^3 ;
       N2(i) = Le*csi*(1 - csi)^2 ;
       N3(i) = 3*csi^2 - 2*csi^3 ;
       N4(i) = -1.*Le*(csi^2 - csi^3) ;
   end
% % Plot of base functions Ni(x) over one single element
   figure ;
   hold on;
   plot(xePlot,N1,'-ro');
   plot(xePlot,N3,'-bs');
   hold off ;
   xlabel('x [m]') ; ylabel('Shape functions') ;
   save_plot(case_dir,'shape_functions_N1_N3') ;
   
   figure ;
   hold on;
   plot(xePlot,N2,'-ro');
   plot(xePlot,N4,'-bs');
   hold off ;
   xlabel('x [m]') ; ylabel('Shape functions [m]') ;
   save_plot(case_dir,'shape_functions_N2_N4') ;
% 
% % Vector of x coordinates of points to plot along the structure
   NPlot = NpptPlot + (Ne - 1) * (NpptPlot - 1) ;
   xPlot = zeros(NPlot,1) ;
   for i=1:NPlot
       xPlot(i) = (i-1) * dx ;
   end
% 
% % Vector of vertical displacements along the structure Vx
   Vx1 = zeros(NPlot,1) ;
   Vx2 = zeros(NPlot,1) ;
% % Element 1
   for i=1:NePlot
       Vx1(i) = N1(i)*X1(1) + N2(i)*X1(2) + N3(i)*X1(3) + N4(i)*X1(4) ;
       Vx2(i) = N1(i)*X2(1) + N2(i)*X2(2) + N3(i)*X2(3) + N4(i)*X2(4) ;
   end 
% %   figure ;
% %   hold on;
% %   plot(xePlot,Vx(1:NePlot),'-ro');
% %   hold off ;
   
% % Boucle sur les autres elements  
   for e=2:Ne
      i_start = NePlot + 1 + (e-2)*(NePlot - 1) ;
      i_fin = NePlot + (e-1)*(NePlot - 1) ;
      ind_1 = 2*e - 1 ;
      ind_2 = 2*e  ;
      ind_3 = 2*e + 1 ;
      ind_4 = 2*e + 2 ;
      
      for i=1:(NePlot-1)
          ii = i_start + i - 1 ; 
          Vx1(ii) = N1(i+1)*X1(ind_1) + N2(i+1)*X1(ind_2) + N3(i+1)*X1(ind_3) + N4(i+1)*X1(ind_4) ;
          Vx2(ii) = N1(i+1)*X2(ind_1) + N2(i+1)*X2(ind_2) + N3(i+1)*X2(ind_3) + N4(i+1)*X2(ind_4) ; 
      end
   end
   figure ;
   hold on;
   title(['Mode n° 1, frequency ',num2str(freq1),' Hz']) ;
   plot(xPlot,Vx1,'-r');
   hold off ;
   xlabel('x [m]') ; ylabel('Mode shape (arbitrary scale)') ;
   save_plot(case_dir,'structural_mode_1') ;
%  
   figure ;
   hold on;
   title(['Mode n° 2, frequency ',num2str(freq2),' Hz']) ;
   plot(xPlot,Vx2,'-b');
   hold off ;
   xlabel('x [m]') ; ylabel('Mode shape (arbitrary scale)') ;
   save_plot(case_dir,'structural_mode_2') ;


   
% % % ANIMATION MODE 1
% %   set(gca,'nextplot','replacechildren');
% %   for tt=1:100
% %       coeff = (tt-1)/99 ;
% %       plot(xPlot,coeff*Vx1,'-r')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end
% %   for tt=1:100
% %       coeff = 1 - (tt-1)/99 ;
% %       plot(xPlot,coeff*Vx1,'-r')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end
% %   for tt=1:100
% %       coeff = -(tt-1)/99 ;
% %       plot(xPlot,coeff*Vx1,'-r')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end
% %   for tt=1:100
% %       coeff = -1 + (tt-1)/99 ;
% %       plot(xPlot,coeff*Vx1,'-r')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end
% % 
% % % ANIMATION MODE 2
% %   set(gca,'nextplot','replacechildren');
% %   for tt=1:100
% %       coeff = (tt-1)/99 ;
% %       plot(xPlot,coeff*Vx2,'-b')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end
% %   for tt=1:100
% %       coeff = 1 - (tt-1)/99 ;
% %       plot(xPlot,coeff*Vx2,'-b')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end
% %   for tt=1:100
% %       coeff = -(tt-1)/99 ;
% %       plot(xPlot,coeff*Vx2,'-b')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end
% %   for tt=1:100
% %       coeff = -1 + (tt-1)/99 ;
% %       plot(xPlot,coeff*Vx2,'-b')
% %       axis equal
% %       Film(tt) = getframe ;
% %   end 
% % =========================================================================
% % =========================================================================
%{
coeff_Afe = alpha ;
Afe = coeff_Afe * [   -1/2     Le/10       1/2     -Le/10   ; 
    -Le/10      0        Le/10  -(Le^2)/60 ;
    -1/2     -Le/10       1/2      Le/10   ;
    Le/10   (Le^2)/60   -Le/10      0       ] ; 



Kstar=K_red - Afe(Nddl_red)
B = [zeros(Nddl_red), ones(Nddl_red);
    -inv(M_red)*Kstar, -inv(M_red)*Ad_red];


B

[V, Lambda] = eig(B);

lambda = diag(Lambda);

sigma = real(lambda);
omega = imag(lambda);

Freq_aero = abs(omega)/(2*pi);
%}

% =========================================================================
% MODAL ANALYSIS OF THE COUPLED AEROELASTIC SYSTEM
% =========================================================================

% Augmented first-order system : dz/dt = B*z

   B = [zeros(Nddl_red), eye(Nddl_red) ; -(M_red \ Kstar), -(M_red \ Ad_red)] ;
%  B

   % Search for eigenvalues and eigenvectors
   [V, Lambda] = eig(B) ;

% Extracting the eigenvalues
   lambda_aero = diag(Lambda) ;

% Real and imaginary parts of the aeroelastic eigenvalues
   sigma = real(lambda_aero) ;
   omega = imag(lambda_aero) ;

% Aeroelastic frequencies
   Freq_aero = abs(omega)/(2*pi) ;

% Display of aeroelastic modal analysis results
   disp('Aeroelastic eigenvalues :') ;
   disp(lambda_aero) ;

   disp('Growth rates [1/s] :') ;
   disp(sigma) ;

   disp('Aeroelastic frequencies [Hz] :') ;
   disp(Freq_aero) ;

% =========================================================================
% AEROELASTIC STABILITY ANALYSIS : MACH NUMBER SWEEP
% =========================================================================

% Range of Mach numbers
%   Mach = 1.6:0.1:5 ;
   Mach = 1.6:0.001:5 ;
   Nmach = numel(Mach) ;

% Aerodynamic matrices independent of Mach number
   Ad0 = Ad_red / beta ;
   Af0 = Af_red / alpha ;

% Additional parametric study (Ne = Ne_ref)
   for ip = 1:numel(Pressure_list)
      a_param = sqrt(gam*Pressure_list(ip)/rho_inf) ;
      for kp = 1:numel(Mach_param)
         Mp = Mach_param(kp) ;
         Up = Mp*a_param ;
         alpha_p = rho_inf*Up^2/sqrt(Mp^2-1) ;
         beta_p = rho_inf*Up*(Mp^2-2)/(Mp^2-1)^(3/2) ;
         B_param = [zeros(Nddl_red), eye(Nddl_red) ;
                    -(M_red \ (K_red+alpha_p*Af0)), ...
                    -(M_red \ (beta_p*Ad0))] ;
         Sigma_param(kp,panel_model,ip) = max(real(eig(B_param))) ;
      end
   end


% Maximum real part of the aeroelastic eigenvalues
   Sigma_max = zeros(Nmach,1) ;

% Storage of aeroelastic modal frequencies and growth rates
   Freq_modes = NaN(Nmach,Nddl_red) ;
   Sigma_modes = NaN(Nmach,Nddl_red) ;

% Loop over Mach numbers
   for k = 1:Nmach

      % Freestream velocity
      M_inf_k = Mach(k) ;
      u_inf_k = M_inf_k * a_inf ;

      % Aerodynamic coefficients
      alpha_k = rho_inf*u_inf_k^2/sqrt(M_inf_k^2-1.) ;
      beta_k  = rho_inf*u_inf_k*(M_inf_k^2-2.) ...
                /(M_inf_k^2-1.)^(3/2) ;

      % Reduced aerodynamic matrices
      Ad_red_k = beta_k * Ad0 ;
      Af_red_k = alpha_k * Af0 ;

      % Aeroelastic stiffness matrix
      Kstar_k = K_red + Af_red_k ;

      % Augmented first-order system
      B_k = [zeros(Nddl_red), eye(Nddl_red) ;
             -(M_red \ Kstar_k), -(M_red \ Ad_red_k)] ;

      % Aeroelastic eigenvalues
      lambda_k = eig(B_k) ;

      % Maximum growth rate
      Sigma_max(k) = max(real(lambda_k)) ;
            % Selection of eigenvalues with positive imaginary part
      lambda_pos = lambda_k(imag(lambda_k) > 0) ;

      % Sorting according to increasing frequency
      %     [~,ind_sort] = sort(imag(lambda_pos)) ;
      %     lambda_pos = lambda_pos(ind_sort) ;

      % Sorting by frequency and growth rate
      freq_sort = round(imag(lambda_pos)/(2*pi),6) ;

      [~,ind_sort] = sortrows( ...
                     [freq_sort, real(lambda_pos)],[1 2]) ;

      lambda_pos = lambda_pos(ind_sort) ;

      % Storage of modal frequencies and growth rates
      Nmodes = numel(lambda_pos) ;

      Freq_modes(k,1:Nmodes) = imag(lambda_pos(:)).'/(2*pi) ;
      Sigma_modes(k,1:Nmodes) = real(lambda_pos(:)).' ;

   end

% =========================================================================
% DETERMINATION OF THE CRITICAL MACH NUMBER
% =========================================================================

% First unstable Mach number
   Mach_crit = NaN ;
   ind_crit = find(Sigma_max > 0,1,'first') ;

% Linear interpolation of the stability boundary
   if ~isempty(ind_crit) && ind_crit > 1

      M1 = Mach(ind_crit-1) ;
      M2 = Mach(ind_crit) ;

      sigma1 = Sigma_max(ind_crit-1) ;
      sigma2 = Sigma_max(ind_crit) ;

      Mach_crit = M1 - sigma1*(M2-M1)/(sigma2-sigma1) ;

      fprintf('Critical Mach number = %.6f\n',Mach_crit) ;

   elseif isempty(ind_crit)

      disp('No instability detected in the Mach range.') ;

   else

      disp('The system is already unstable at the first Mach number.') ;

   end

   Mach_conv(imesh) = Mach_crit ;
   Freq_crit_modal = NaN ;
   if isfinite(Mach_crit)
      u_crit = Mach_crit*a_inf ;
      alpha_crit = rho_inf*u_crit^2/sqrt(Mach_crit^2-1) ;
      beta_crit = rho_inf*u_crit*(Mach_crit^2-2)/(Mach_crit^2-1)^(3/2) ;
      B_crit = [zeros(Nddl_red), eye(Nddl_red) ;
                -(M_red \ (K_red+alpha_crit*Af0)), ...
                -(M_red \ (beta_crit*Ad0))] ;
      lambda_crit = eig(B_crit) ;
      [~,i_crit] = max(real(lambda_crit)) ;
      Freq_crit_modal = abs(imag(lambda_crit(i_crit)))/(2*pi) ;
   end
   fprintf('Modal flutter frequency = %.4f Hz\n',Freq_crit_modal) ;
   writetable(table(Mach(:),Sigma_max,Freq_modes(:,1),Freq_modes(:,2), ...
                    Sigma_modes(:,1),Sigma_modes(:,2), ...
                    'VariableNames',{'Mach','Sigma_max','f1_Hz','f2_Hz','sigma1','sigma2'}), ...
                    fullfile(case_dir,'modal_results.csv')) ;

% % indice de la première valeur positive de Sigma_max
%    Mach_stable = find(Sigma_max > 0,1,'first') 

% =========================================================================
% POST-PROCESSING : AEROELASTIC STABILITY DIAGRAM
% =========================================================================

   figure ;
   hold on ;

   plot(Mach,Sigma_max,'-bo') ;
   yline(0,'--k') ;

   xlabel('Mach number M_{\infty}') ;
   ylabel('Maximum growth rate [1/s]') ;
   title('Aeroelastic stability diagram') ;

   grid on ;
   hold off ;
   save_plot(case_dir,'modal_stability') ;

% =========================================================================
% POST-PROCESSING : AEROELASTIC FREQUENCIES
% =========================================================================

   figure ;
   hold on ;

%  plot(Mach,Freq_modes,'LineWidth',1.5) ;

   plot(Mach,Freq_modes(:,1:2),'LineWidth',1.5) ;

   if ~isempty(ind_crit) && ind_crit > 1
      xline(Mach_crit,'--k','Critical Mach') ;
   end

   xlabel('Mach number M_{\infty}') ;
   ylabel('Aeroelastic frequency [Hz]') ;
   title('Aeroelastic frequency diagram') ;
   legend('Mode 1','Mode 2','Location','best') ;
   grid on ;
   hold off ;
   save_plot(case_dir,'modal_frequencies') ;

% =========================================================================
% POST-PROCESSING : AEROELASTIC MODAL GROWTH RATES
% =========================================================================

   figure ;
   hold on ;

%  plot(Mach,Sigma_modes,'LineWidth',1.5) ;

   plot(Mach,Sigma_modes(:,1:2),'LineWidth',1.5) ;

   yline(0,'--k') ;

   if ~isempty(ind_crit) && ind_crit > 1
      xline(Mach_crit,'--k','Critical Mach') ;
   end

   xlabel('Mach number M_{\infty}') ;
   ylabel('Growth rate [1/s]') ;
   title('Aeroelastic modal growth rates') ;

   grid on ;
   hold off ;
   save_plot(case_dir,'modal_growth_rates') ;

% =========================================================================
% TIME INTEGRATION OF THE AEROELASTIC SYSTEM : NEWMARK SCHEME
% =========================================================================

% Mach number for time integration
%  Mach_time = 2.3 ;   %Stable case
%   Mach_time = 2.5 ;   %Unstable case
%  Mach_time = 2.3 ;
%  Mach_time = 2.5 ;

% Range of Mach numbers
   Mach_Newmark = 1.6:0.1:5 ;
   Mach_time_all = [] ;
   Freq_time_all = [] ;
   Sigma_time_all = [] ;
   v_time_all = [] ;

% First a coarse sweep, then a smaller step around the sign change
   for pass_time = 1:2
   Nmach_Newmark = numel(Mach_Newmark) ;
   v_sweep = NaN(ntime+1,Nmach_Newmark) ;

% Storage of frequencies and growth rates
   Freq_Newmark_all = NaN(Nmach_Newmark,1) ;
   Sigma_Newmark_all = NaN(Nmach_Newmark,1) ;

% Loop over Mach numbers
   for k_time = 1:Nmach_Newmark

      Mach_time = Mach_Newmark(k_time) ;
      fprintf('Newmark : Mach = %.3f\n',Mach_time) ;
      mach_tag = strrep(sprintf('M_%.3f',Mach_time),'.','p') ;

      % Selected Mach numbers for graphical results
      if panel_model == 1
         show_time_plots = any(abs(Mach_time-[2.3 2.5]) < 1.E-8) ;
      else
         show_time_plots = any(abs(Mach_time-[2.1 2.3]) < 1.E-8) ;
      end

   u_inf_time = Mach_time * a_inf ;

% Aerodynamic coefficients
   alpha_time = rho_inf*u_inf_time^2/sqrt(Mach_time^2-1.) ;
   beta_time  = rho_inf*u_inf_time*(Mach_time^2-2.) ...
                /(Mach_time^2-1.)^(3/2) ;

% Reduced aerodynamic matrices
   Ad_red_time = beta_time * Ad0 ;
   Af_red_time = alpha_time * Af0 ;

% Aeroelastic stiffness matrix
   Kstar_time = K_red + Af_red_time ;

   % INITIAL CONDITIONS
% ==================

% Initial displacement : second structural eigenmode
   U0 = amp_init * X2_red ;

% Initial velocity
   Udot0 = zeros(Nddl_red,1) ;

% Initial acceleration
   Uddot0 = -(M_red \ ...
               (Kstar_time*U0 + Ad_red_time*Udot0)) ;

% NEWMARK PARAMETERS
% ==================
   beta_N  = 1/4 ;
   gamma_N = 1/2 ;

% Effective mass matrix
   M_eff = M_red + gamma_N*dt*Ad_red_time ...
                 + beta_N*dt^2*Kstar_time ;
% Same matrices at every time step : solve once before the loop
   M_eff_Ad = M_eff \ Ad_red_time ;
   M_eff_Kstar = M_eff \ Kstar_time ;

% TIME DISCRETISATION
% ===================
   Time = (0:ntime)*dt ;

% Storage of displacement, velocity and acceleration
   U_hist     = zeros(Nddl_red,ntime+1) ;
   Udot_hist  = zeros(Nddl_red,ntime+1) ;
   Uddot_hist = zeros(Nddl_red,ntime+1) ;

% Initial conditions
   U_hist(:,1)     = U0 ;
   Udot_hist(:,1)  = Udot0 ;
   Uddot_hist(:,1) = Uddot0 ;

% =========================================================================
% TIME-MARCHING : NEWMARK CONSTANT AVERAGE ACCELERATION METHOD
% =========================================================================

   for it = 1:ntime

      % Displacement predictor
      U_pred = U_hist(:,it) ...
             + dt*Udot_hist(:,it) ...
             + dt^2*(1/2-beta_N)*Uddot_hist(:,it) ;

      % Velocity predictor
      Udot_pred = Udot_hist(:,it) ...
                + dt*(1-gamma_N)*Uddot_hist(:,it) ;

      % Acceleration at the next time step
%     Uddot_hist(:,it+1) = -(M_eff \ ...
%           (Ad_red_time*Udot_pred + Kstar_time*U_pred)) ;
      Uddot_hist(:,it+1) = -(M_eff_Ad*Udot_pred ...
                           + M_eff_Kstar*U_pred) ;

      % Displacement correction
      U_hist(:,it+1) = U_pred ...
                    + beta_N*dt^2*Uddot_hist(:,it+1) ;

      % Velocity correction
      Udot_hist(:,it+1) = Udot_pred ...
                       + gamma_N*dt*Uddot_hist(:,it+1) ;

   end

% =========================================================================
% POST-PROCESSING : TIME RESPONSE AT x = a/3
% =========================================================================

% Reconstructing the whole displacement vectors
   U_full_hist = zeros(Nddl,ntime+1) ;
   U_full_hist(free_ddl,:) = U_hist ;

% Position of the observation point
   x_obs = length/3 ;

% Element containing the observation point
   e_obs = min(floor(x_obs/Le)+1,Ne) ;

% Local reduced coordinate
   csi_obs = (x_obs-(e_obs-1)*Le)/Le ;

% Degrees of freedom of the selected element
   edc_obs = [2*e_obs-1, 2*e_obs, ...
              2*e_obs+1, 2*e_obs+2] ;
% Shape functions at the observation point
   N1_obs = 1-3*csi_obs^2+2*csi_obs^3 ;
   N2_obs = Le*csi_obs*(1-csi_obs)^2 ;
   N3_obs = 3*csi_obs^2-2*csi_obs^3 ;
   N4_obs = -Le*(csi_obs^2-csi_obs^3) ;

   N_obs = [N1_obs,N2_obs,N3_obs,N4_obs] ;

% Transversal displacement at x = a/3
   v_obs = N_obs * U_full_hist(edc_obs,:) ;
   v_sweep(:,k_time) = v_obs(:) ;

% Plot of the transversal displacement
   if show_time_plots
   figure ;
   hold on ;

   plot(Time,v_obs,'-b','LineWidth',1.5) ;

   xlabel('Time [s]') ;
   ylabel('Transversal displacement [m]') ;

   title(['Time response at x = a/3, Mach = ', ...
          num2str(Mach_time)]) ;

   grid on ;
   hold off ;
   save_plot(case_dir,['time_response_',mach_tag]) ;
   end

%  e_obs
%  csi_obs
%  edc_obs
%  size(v_obs)

% =========================================================================
% FOURIER ANALYSIS OF THE TIME RESPONSE AT x = a/3
% =========================================================================

% Sampling frequency
   Fs = 1/dt ;

% Number of samples
   Ns = numel(v_obs) ;

% Removing the mean value of the signal
   v_signal = v_obs(:) - mean(v_obs) ;

% Number of FFT points (zero-padding)
   Nfft = 2^nextpow2(8*Ns) ;

% Fast Fourier Transform
   Y = fft(v_signal,Nfft) ;

% Two-sided amplitude spectrum
   P2 = abs(Y/Ns) ;

% Single-sided amplitude spectrum
   P1 = P2(1:Nfft/2+1) ;
   P1(2:end-1) = 2*P1(2:end-1) ;

% Frequency vector
   f_fft = Fs*(0:Nfft/2)'/Nfft ;

% Extraction of the dominant frequency
   [~,ind_fft] = max(P1(2:end)) ;
   ind_fft = ind_fft + 1 ;

   Freq_Newmark = f_fft(ind_fft) ;
   Freq_Newmark_all(k_time) = Freq_Newmark ;
   
   fprintf('Dominant frequency from FFT = %.4f Hz\n', ...
           Freq_Newmark) ;

% Plot of the frequency spectrum
   if show_time_plots
   figure ;
   hold on ;

   plot(f_fft,P1,'-b','LineWidth',1.5) ;

   xline(Freq_Newmark,'--r', ...
         ['f = ',num2str(Freq_Newmark,'%.2f'),' Hz']) ;

   xlabel('Frequency [Hz]') ;
   ylabel('Spectral amplitude [m]') ;

   title(['Fourier spectrum, Mach = ', ...
          num2str(Mach_time)]) ;

   xlim([0 120]) ;

   grid on ;
   hold off ;
   save_plot(case_dir,['fourier_spectrum_',mach_tag]) ;
   end

% =========================================================================
% EXTRACTION OF THE AEROELASTIC GROWTH RATE
% =========================================================================

% Absolute value of the transversal displacement
   v_abs = abs(v_obs) ;

% Detection of local maxima
   ind_peaks = find( ...
       v_abs(2:end-1) > v_abs(1:end-2) & ...
       v_abs(2:end-1) > v_abs(3:end)) + 1 ;

% Time and amplitude of the peaks
   t_peaks = Time(ind_peaks) ;
   A_peaks = v_abs(ind_peaks) ;

% Selection of the second half of the time response
% With beating, the fitted growth rate is only an estimate.
   ind_fit = t_peaks >= Time(end)/2 ;

   t_fit = t_peaks(ind_fit) ;
   A_fit = A_peaks(ind_fit) ;

% Linear regression of the logarithmic amplitude
   if numel(t_fit) < 3 || any(~isfinite(A_fit) | A_fit <= 0)
      warning('Insufficient valid peaks for Mach %.3f',Mach_time) ;
      continue ;
   end
   p_fit = polyfit(t_fit,log(A_fit),1) ;

% Growth rate
   Sigma_Newmark = p_fit(1) ;
   Sigma_Newmark_all(k_time) = Sigma_Newmark ;

% Initial amplitude of the fitted exponential
   A0_fit = exp(p_fit(2)) ;

   fprintf('Growth rate from Newmark = %.4f 1/s\n', ...
           Sigma_Newmark) ;

% Exponential envelope
   Time_fit = linspace(t_fit(1),Time(end),1000) ;
   Envelope = A0_fit*exp(Sigma_Newmark*Time_fit) ;

% Plot of the time response and fitted envelope
   if show_time_plots
   figure ;
   hold on ;

   plot(Time,v_obs,'-b','LineWidth',1.5) ;

   plot(t_fit,A_fit,'ok','MarkerSize',5) ;

   plot(Time_fit,Envelope,'--r','LineWidth',1.5) ;
   plot(Time_fit,-Envelope,'--r','LineWidth',1.5) ;

   xlabel('Time [s]') ;
   ylabel('Transversal displacement [m]') ;

   title(['Exponential envelope, Mach = ', ...
          num2str(Mach_time)]) ;

   legend('Time response','Selected peaks', ...
          'Fitted envelope','Location','best') ;

   grid on ;
   hold off ;
   save_plot(case_dir,['exponential_envelope_',mach_tag]) ;
   end

% Plot of the logarithmic amplitude
   if show_time_plots
   figure ;
   hold on ;

   plot(t_fit,log(A_fit),'ob') ;

   plot(t_fit,polyval(p_fit,t_fit), ...
        '-r','LineWidth',1.5) ;

   xlabel('Time [s]') ;
   ylabel('Logarithmic amplitude') ;

   title('Linear regression of the growth rate') ;

   legend('Numerical peaks','Linear regression', ...
          'Location','best') ;

   grid on ;
   hold off ;
   save_plot(case_dir,['logarithmic_regression_',mach_tag]) ;
   end

   end   % End of the loop over Mach numbers

% Keep the results of both sweeps
   Mach_time_all = [Mach_time_all; Mach_Newmark(:)] ;
   Freq_time_all = [Freq_time_all; Freq_Newmark_all] ;
   Sigma_time_all = [Sigma_time_all; Sigma_Newmark_all] ;
   v_time_all = [v_time_all, v_sweep] ;

   if pass_time == 1
      [~,ind_time] = critical_mach(Mach_Newmark,Sigma_Newmark_all) ;
      if isempty(ind_time), break ; end
      % 0.005 instead of 0.1 close to the critical Mach number
      Mach_Newmark = linspace(Mach_Newmark(ind_time-1), ...
                              Mach_Newmark(ind_time),21) ;
      Mach_Newmark = Mach_Newmark(2:end-1) ;
   end
   end   % End of the two sweeps

   [Mach_Newmark,ind_time_sort] = sort(Mach_time_all) ;
   Freq_Newmark_all = Freq_time_all(ind_time_sort) ;
   Sigma_Newmark_all = Sigma_time_all(ind_time_sort) ;
   v_time_all = v_time_all(:,ind_time_sort) ;

% =========================================================================
% CRITICAL MACH NUMBER : NEWMARK METHOD
% =========================================================================
   [Mach_crit_Newmark,ind_time] = critical_mach(Mach_Newmark,Sigma_Newmark_all) ;
   Freq_crit_Newmark = NaN ;
   if ~isempty(ind_time)
      Freq_crit_Newmark = interp1(Mach_Newmark(ind_time-1:ind_time), ...
                         Freq_Newmark_all(ind_time-1:ind_time),Mach_crit_Newmark) ;
      fprintf('Critical Mach number (Newmark, estimate) = %.6f\n',Mach_crit_Newmark) ;
      fprintf('Flutter frequency (Newmark) = %.4f Hz\n',Freq_crit_Newmark) ;
   else
      disp('No stable-to-unstable crossing detected with Newmark.') ;
   end
   fprintf('Critical Mach number (modal) = %.6f\n',Mach_crit) ;

% Save numerical results for the report
   writetable(table(Mach_Newmark,Freq_Newmark_all,Sigma_Newmark_all, ...
                    'VariableNames',{'Mach','Frequency_Hz','Growth_rate'}), ...
                    fullfile(case_dir,'newmark_results.csv')) ;
   writetable(table(Ne,dt,Tfinal,Mach_crit,Freq_crit_modal, ...
                    Mach_crit_Newmark,Freq_crit_Newmark), ...
                    fullfile(case_dir,'flutter_summary.csv')) ;
   save(fullfile(case_dir,'time_responses.mat'),'Time','Mach_Newmark','v_time_all') ;

% =========================================================================
% POST-PROCESSING : NEWMARK FREQUENCY DIAGRAM
% =========================================================================
   figure ;
   hold on ;
   plot(Mach_Newmark,Freq_Newmark_all,'-bo','LineWidth',1.5) ;
   xlabel('Mach number M_{\infty}') ;
   ylabel('Dominant frequency [Hz]') ;
   title('Frequency diagram - Newmark method') ;
   if isfinite(Mach_crit_Newmark)
      xline(Mach_crit_Newmark,'--k','Critical Mach') ;
   end
   grid on ;
   hold off ;
   save_plot(case_dir,'newmark_frequencies') ;

% =========================================================================
% POST-PROCESSING : NEWMARK GROWTH RATE DIAGRAM
% =========================================================================
   figure ;
   hold on ;
   plot(Mach_Newmark,Sigma_Newmark_all,'-bo','LineWidth',1.5) ;
   yline(0,'--k') ;
   if isfinite(Mach_crit_Newmark)
      xline(Mach_crit_Newmark,'--k','Critical Mach') ;
   end
   xlabel('Mach number M_{\infty}') ;
   ylabel('Growth rate [1/s]') ;
   title('Growth rate diagram - Newmark method') ;
   grid on ;
   hold off ;
   save_plot(case_dir,'newmark_growth_rates') ;

% Comparison of the two methods
   figure ;
   hold on ;
   h1 = plot(Mach,Freq_modes(:,1),'--','LineWidth',1.2) ;
   h2 = plot(Mach,Freq_modes(:,2),'--','LineWidth',1.2) ;
   h3 = plot(Mach_Newmark,Freq_Newmark_all,'ko','MarkerSize',4) ;
   xlabel('Mach number M_{\infty}') ; ylabel('Frequency [Hz]') ;
   legend([h1 h2 h3],'Modal branch 1','Modal branch 2','Newmark FFT', ...
          'Location','best') ;
   grid on ; hold off ;
   save_plot(case_dir,'comparison_frequencies') ;

   figure ;
   hold on ;
   h1 = plot(Mach,Sigma_max,'-b','LineWidth',1.5) ;
   h2 = plot(Mach_Newmark,Sigma_Newmark_all,'ko','MarkerSize',4) ;
   yline(0,'--k') ;
   xlabel('Mach number M_{\infty}') ; ylabel('Growth rate [1/s]') ;
   legend([h1 h2],'Modal maximum','Newmark envelope','Location','best') ;
   grid on ; hold off ;
   save_plot(case_dir,'comparison_growth_rates') ;

      end   % End of the mesh loop

% Convergence results for this configuration
   writetable(table(Ne_list(:),f1_conv,f2_conv,Mach_conv, ...
                    'VariableNames',{'Ne','f1_Hz','f2_Hz','Mach_crit'}), ...
                    fullfile(case_dir,'mesh_convergence.csv')) ;
   figure ;
   semilogx(Ne_list,Mach_conv,'-bo','LineWidth',1.5) ;
   xlabel('Number of elements') ; ylabel('Critical Mach number') ;
   grid on ;
   save_plot(case_dir,'mesh_convergence_flutter') ;

   figure ;
   semilogx(Ne_list,f1_conv,'-ro',Ne_list,f2_conv,'-bs','LineWidth',1.5) ;
   xlabel('Number of elements') ; ylabel('Natural frequency [Hz]') ;
   legend('Mode 1','Mode 2','Location','best') ; grid on ;
   save_plot(case_dir,'mesh_convergence_frequencies') ;

   end   % End of the loop over panel models

% Combined parametric stability diagram
   figure('Color','w') ;
   hold on ;
   h1 = plot(Mach_param,Sigma_param(:,1,1),'-b','LineWidth',1.5) ;
   h2 = plot(Mach_param,Sigma_param(:,1,2),'--b','LineWidth',1.5) ;
   h3 = plot(Mach_param,Sigma_param(:,2,1),'-r','LineWidth',1.5) ;
   h4 = plot(Mach_param,Sigma_param(:,2,2),'--r','LineWidth',1.5) ;
   yline(0,'--k') ;
   xlabel('Mach number M_{\infty}') ;
   ylabel('Maximum growth rate [1/s]') ;
   title('Influence of pressure and boundary conditions') ;
   legend([h1 h2 h3 h4], 'Simply supported - 13000 Pa', ...
          'Simply supported - 25714 Pa', 'Clamped - 13000 Pa', ...
          'Clamped - 25714 Pa','Location','best') ;
   xlim([1.6 5]) ;
   grid on ;
   hold off ;
   save_plot(output_dir,'parametric_stability') ;
   writetable(table(Mach_param(:),Sigma_param(:,1,1), ...
                    Sigma_param(:,1,2),Sigma_param(:,2,1), ...
                    Sigma_param(:,2,2),'VariableNames', ...
                    {'Mach','SS_13000','SS_25714','CL_13000','CL_25714'}), ...
                    fullfile(output_dir,'parametric_stability.csv')) ;

   fprintf('\nResults saved in : %s\n',output_dir) ;
end

% =========================================================================
% Functions used for the convergence study and the export of results
% =========================================================================
function [mc,ic] = critical_mach(mach,growth)
   mc = NaN ;
   ic = [] ;
   mach = mach(:) ; growth = growth(:) ;
   if numel(mach) < 2 || ~isfinite(growth(1)) || growth(1) > 0
      return ;
   end
   ic = find(isfinite(growth(1:end-1)) & isfinite(growth(2:end)) & ...
             growth(1:end-1) <= 0 & growth(2:end) > 0,1,'first') ;
   if ~isempty(ic)
      ic = ic+1 ;
      mc = mach(ic-1) - growth(ic-1)*(mach(ic)-mach(ic-1)) ...
                        /(growth(ic)-growth(ic-1)) ;
   end
end

function mc = modal_limit(M,K,Ad0,Af0,rho,a_inf)
% Same modal analysis, with a coarse sweep followed by a local 0.001 step
   n = size(M,1) ;
   MK = M \ K ;
   MAd = M \ Ad0 ;
   MAf = M \ Af0 ;
   mach = 1.6:0.1:5 ;
   growth = zeros(numel(mach),1) ;
   for pass = 1:2
      for j = 1:numel(mach)
         u = mach(j)*a_inf ;
         alpha = rho*u^2/sqrt(mach(j)^2-1) ;
         beta = rho*u*(mach(j)^2-2)/(mach(j)^2-1)^(3/2) ;
         B = [zeros(n),eye(n); -(MK+alpha*MAf),-beta*MAd] ;
         growth(j) = max(real(eig(B))) ;
      end
      [mc,ic] = critical_mach(mach,growth) ;
      if pass == 2 || isempty(ic), break ; end
      mach = (round(mach(ic-1)*1000):round(mach(ic)*1000))/1000 ;
      growth = zeros(numel(mach),1) ;
   end
end

function save_plot(folder,name)
   fig = gcf ;
   %Keep only the figures needed for the report
   export_all = true ;
   [~,case_name] = fileparts(folder) ;
   common_plots = {'structural_mode_1','structural_mode_2', ...
                   'mesh_convergence_flutter','mesh_convergence_frequencies', ...
                   'comparison_frequencies','comparison_growth_rates'} ;
   if strcmp(case_name,'simply_supported')
      time_plots = {'time_response_M_2p300','time_response_M_2p500', ...
                    'fourier_spectrum_M_2p500','logarithmic_regression_M_2p500'} ;
   else
      time_plots = {'time_response_M_2p100','time_response_M_2p300'} ;
   end
   if export_all || any(strcmp(name,[common_plots,time_plots]))
      exportgraphics(fig,fullfile(folder,[name,'.pdf']),'ContentType','vector') ;
   end
   close(fig) ;
end
