/* Copyright (c) 2022 Oscar Garcia-Montero
 * All rights reserved. */
 #include <iostream>
 #include <math.h>
 #include <sstream>
 #include <sys/stat.h>
 #include <filesystem>
 #include <vector>
#include <algorithm>


#include "include/charges.h"
#include "include/model_gbw.h"
#include "include/table_io.h"

namespace fs = std::filesystem;

Charges::Charges(){}
Charges::Charges(Config ConfInput){
  config=Config(ConfInput);

  // Thickness is never split across jobs, so this can be demanded up front. It
  // also keeps NT=1 from reaching set_dT, where the spacing would come out inf.
  // The matching requirement on NETA lives in MakeGrid instead, so that a table
  // can still be built one rapidity slice at a time.
  if(config.get_NT() < 4){
    std::cerr<<"\n[ Charges::FATAL ] the tables are interpolated bicubically in"
             <<" thickness and need at least 4 nodes there; this run asks for NT="
             <<config.get_NT()<<".\n  Raise 'Thickness: NT'.\n"<<std::endl;
    exit(EXIT_FAILURE);
  }

  check_for_tabs_folders();
  bool is_imported=import_charges(); // Import charges from computed table.

  // std::cerr<< "ETAS config" << config.get_ETAMIN() << "\t" << config.get_ETAMAX() << std::endl;
  // std::cerr<< "ETAS config_set" << config_set.get_ETAMIN() << "\t" << config_set.get_ETAMAX() << std::endl;

  if(!is_imported){
    call_models(); // Calls the models if there are no matching set of tables
    if(config.is_table_only()){
      std::cout<<"[ Charges ] Tables written to "<<path_to_set
               <<". 'Output: TableOnly' is set, so they are not read back and no"
               <<" events are generated.\n"
               <<"            Merge the slices, then run with TableOnly off."
               <<std::endl;
      // Not just a return: the caller would carry on into event generation with
      // a Charges whose splines were never allocated. The job's work is done.
      exit(EXIT_SUCCESS);
    }
    is_imported=import_charges();// Imports the newly constructed tables
    if(is_imported){initialized = true;}
  }
  if(!is_imported){std::cerr<<"Error after importing newly constructed charges!"<<std::endl;exit(EXIT_FAILURE);}
  // set_output_tests();
  // Set the safety Tmin
  safe_Tmin = 1.1*config_set.get_TMin();
  T_cut = config.get_TCut();
}

Charges::~Charges(){
  for (int i = 0; i < NETA; i++) {
    gsl_spline2d_free(e_g_spl[i]);
    gsl_interp_accel_free (xaccEG[i]);
    gsl_interp_accel_free (yaccEG[i]);
	}

  for (int i = 0; i < NQComp; i++) {
    gsl_spline2d_free(N0u_spl[i]);
    gsl_spline2d_free(N0d_spl[i]);
    gsl_spline2d_free(N0s_spl[i]);

    gsl_spline2d_free(N1u_spl[i]);
    gsl_spline2d_free(N1d_spl[i]);
    gsl_spline2d_free(N1s_spl[i]);

    gsl_interp_accel_free (xaccN0u[i]);
    gsl_interp_accel_free (yaccN0u[i]);
    gsl_interp_accel_free (xaccN1u[i]);
    gsl_interp_accel_free (yaccN1u[i]);

    gsl_interp_accel_free (xaccN0d[i]);
    gsl_interp_accel_free (yaccN0d[i]);
    gsl_interp_accel_free (xaccN1d[i]);
    gsl_interp_accel_free (yaccN1d[i]);

    gsl_interp_accel_free (xaccN0s[i]);
    gsl_interp_accel_free (yaccN0s[i]);
    gsl_interp_accel_free (xaccN1s[i]);
    gsl_interp_accel_free (yaccN1s[i]);
  }
}

//Fill-in Functions

void Charges::MakeGrid(){

  // Everything sized here describes the tables, so it comes from the config
  // they were built with, never from the config of this run.
  NX=config_set.get_NT();NY=config_set.get_NT();
  NETA=config_set.get_NETA();
  // Same requirement as in the constructor, applied to the tables actually
  // found on disk: with the coverage check they need not share the run's grid.
  if(NETA < 4 || NX < 4){
    std::cerr<<"\n[ Charges::FATAL ] tables in "<<path_to_set<<" were built with"
             <<" NETA="<<NETA<<" and NT="<<NX
             <<", below the 4 nodes bicubic interpolation needs.\n"
             <<"  If these are one slice of a table being built across jobs, that"
             <<" job should set 'Output: TableOnly: True', which stops\n"
             <<"  before this point. Otherwise delete that directory so the tables"
             <<" are rebuilt on a usable grid.\n"<<std::endl;
    exit(EXIT_FAILURE);
  }
  eta_tab.assign(NETA,0.0);
  e_g_spl = new gsl_spline2d*[NETA] ;

  xaccEG = new gsl_interp_accel*[NETA] ;
  yaccEG = new gsl_interp_accel*[NETA] ;

  N0u_spl = new gsl_spline2d*[NQComp] ;
  N1u_spl = new gsl_spline2d*[NQComp] ;

  N0d_spl = new gsl_spline2d*[NQComp] ;
  N1d_spl = new gsl_spline2d*[NQComp] ;

  N0s_spl = new gsl_spline2d*[NQComp] ;
  N1s_spl = new gsl_spline2d*[NQComp] ;

  xaccN0u = new gsl_interp_accel*[NQComp] ;
  yaccN0u = new gsl_interp_accel*[NQComp] ;

  xaccN0d = new gsl_interp_accel*[NQComp] ;
  yaccN0d = new gsl_interp_accel*[NQComp] ;

  xaccN0s = new gsl_interp_accel*[NQComp] ;
  yaccN0s = new gsl_interp_accel*[NQComp] ;

  xaccN1u = new gsl_interp_accel*[NQComp] ;
  yaccN1u = new gsl_interp_accel*[NQComp] ;

  xaccN1d = new gsl_interp_accel*[NQComp] ;
  yaccN1d = new gsl_interp_accel*[NQComp] ;

  xaccN1s = new gsl_interp_accel*[NQComp] ;
  yaccN1s = new gsl_interp_accel*[NQComp] ;

  if(config.get_Verbose()>VerboseLevel::None){std::cout<<"[ Charges ] Grid created for Charges."<<std::endl;}

}
 
bool Charges::import_charges(){

  bool import_is_success=true;
  bool is_table_set=check_sets();
  // If set is found, import
  if(is_table_set){
    MakeGrid();
    import_is_success = import_is_success && read_in_energy_gluons();
    if(config.get_Verbose()>VerboseLevel::Minimal){std::cout<< "[ Charges ] Gluon energy density    -->  Imported " << std::endl;}
    import_is_success = import_is_success && read_in_nK_quark(0, QuarkID::u );
    import_is_success = import_is_success && read_in_nK_quark(1, QuarkID::u );
    if(config.get_Verbose()>VerboseLevel::Minimal){std::cout<< "[ Charges ] U-Quark constructions   -->  Imported "<< std::endl;}
    import_is_success = import_is_success && read_in_nK_quark(0, QuarkID::d );
    import_is_success = import_is_success && read_in_nK_quark(1, QuarkID::d );
    if(config.get_Verbose()>VerboseLevel::Minimal){std::cout<< "[ Charges ] D-Quark constructions   -->  Imported "<< std::endl;}
    import_is_success = import_is_success && read_in_nK_quark(0, QuarkID::s );
    import_is_success = import_is_success && read_in_nK_quark(1, QuarkID::s );
    if(config.get_Verbose()>VerboseLevel::Minimal){std::cout<< "[ Charges ] S-Quark constructions   -->  Imported "<< std::endl;}
    import_is_success=true;
    if(config.get_Verbose()==VerboseLevel::Minimal){std::cout<< "[ Charges ] All charges  -->  Imported " << std::endl;}

  }
  else{import_is_success=false;}

  return import_is_success;
}

bool Charges::call_models(){

  bool call_is_success=false;
  if(config.get_model()== Model::GBW ){
    GBW gbw(config);
    gbw.MakeTable(path_to_set);
  }
  if(config.get_model()== Model::IPSat ){
    IPSat ipsat(config);
    ipsat.MakeTable(path_to_set);
  }
  if(config.get_model()== Model::MV ){
    MV mv(config);
    mv.MakeTable(path_to_set);
  }
  return call_is_success;
}

bool Charges::check_sets(){
  bool is_computed =false;
  int set=0;// counter for the sets (which are numbered as Setn, n={0,...,N})
  path_to_set=get_set_name(set);
  bool is_path=IsPathExist(path_to_set);

  while (is_path) {
    is_computed = check_config();// Checks configfiles match
    if(is_computed){break;}
    else{
      set++;
      path_to_set=get_set_name(set);// goes to next Set and
      is_path=IsPathExist(path_to_set); // checks if exists

    }
  }

  return is_computed;
}

bool Charges::check_config(){
  bool is_config=true;
  // std::string line,name_t,value_t;

  std::ostringstream path_to_config;
  path_to_config << path_to_set<< "/config.yaml" ;

  Config * set_conf= new Config(path_to_config.str());

  /// Grid Comparison

  is_config = is_config && config.compare_grid_parameters(set_conf,double_tolerance);
  is_config = is_config && config.compare_model_parameters(set_conf,double_tolerance);
  is_config = is_config && config.compare_collEnergy(set_conf->get_collEnergy(), double_tolerance);
  is_config = is_config && config.compare_PDF_parameters(set_conf, double_tolerance);
  is_config = is_config && config.compare_Thickness_parameters(set_conf, double_tolerance);
  if(is_config){config_set = Config(path_to_config.str());}
  if(is_config && config.get_Verbose_int()>0){
    std::cout<<"[ Charges ] Tables tabulated on T in ["
             <<config_set.get_TMin()<<","<<config_set.get_TMax()<<"] with NT="
             <<config_set.get_NT()<<" (dT="
             <<(config_set.get_TMax()-config_set.get_TMin())/(config_set.get_NT()-1.)
             <<"); this run asks for ["<<config.get_TMin()<<","<<config.get_TMax()
             <<"] with NT="<<config.get_NT()<<".\n"
             <<"            Tables tabulated on eta in ["<<config_set.get_ETAMIN()
             <<","<<config_set.get_ETAMAX()<<"] with NETA="<<config_set.get_NETA()
             <<"; this run asks for ["<<config.get_ETAMIN()<<","<<config.get_ETAMAX()
             <<"] with NETA="<<config.get_NETA()<<".\n"
             <<"            Values between tabulated nodes are interpolated, so a"
             <<" finer run grid does not add resolution."<<std::endl;
  }
  return is_config;
}


//////////////////////////////
////////// TOOLS /////////////
//////////////////////////////

bool Charges::IsPathExist(const std::string &s){
	struct stat buffer;
	return (stat (s.c_str(), &buffer) == 0);
}

void Charges::check_for_tabs_folders(){
  std::ostringstream tabspath;
  fs::path PWD = fs::current_path();
  tabspath << PWD.string() << "/tabs" ;
  if(!IsPathExist(tabspath.str())){ fs::create_directories(tabspath.str()); }

  if(config.get_model()== Model::GBW ){
    std::ostringstream gbwpath;
    gbwpath << PWD.string()<< "/tabs/GBW" ;
    path_to_tabs = gbwpath.str();
    if(!IsPathExist(path_to_tabs)){ fs::create_directories(path_to_tabs );}
  }
  if(config.get_model()== Model::IPSat ){
    std::ostringstream ipsatpath;
    ipsatpath << PWD.string()<< "/tabs/IPSat" ;
    path_to_tabs = ipsatpath.str();
    if(!IsPathExist(path_to_tabs)){ fs::create_directories( path_to_tabs);}
  }
  if(config.get_model()== Model::MV ){
    std::ostringstream mvpath;
    mvpath << PWD.string()<< "/tabs/MV" ;
    path_to_tabs = mvpath.str();
    if(!IsPathExist(path_to_tabs)){ fs::create_directories(path_to_tabs );}
  }

}

std::string Charges::get_set_name(int n){
  std::ostringstream temppath;
  temppath << path_to_tabs<< "/Set"<< n;
  return temppath.str();
}


void Charges::get_name_and_value(std::string testline,std::string &name, std::string &value){
  std::string line_temp= testline;
  int pos = line_temp.find(":");
  name = line_temp.substr(0,pos);
  value = line_temp.substr(pos+1, line_temp.length()-pos );
  name.erase(std::remove(name.begin(),name.end(), ' '),name.end());
  value.erase(std::remove(value.begin(),value.end(), ' '),value.end());
}

////// Read in routines

bool Charges::read_in_energy_gluons(){

  bool is_read=true;
  std::ostringstream tablename;
  tablename << path_to_set <<"/"<< gluon_energy_table_name ;

  FILE *table = TableIO::open_or_exit(tablename.str());
  const long expected_rows = long(NETA)*long(NX)*long(NY);
  long row = 0;
  double y_t,T1_t,T2_t,edensG_t;

  std::vector<double> T1Grid(NX*NY);
  std::vector<double> T2Grid(NX*NY);
  std::vector<double> T1array(NX);
  std::vector<double> T2array(NY);
  std::vector<double> etau0_g(NX*NY);
  for (int iY=0; iY < NETA; iY++)
  {
    for (int i1=0; i1 < NX; i1++)
    {
      for (int i2=0; i2 < NY; i2++)
      {
        if (fscanf(table,"%lf %lf %lf %lf", &y_t,&T1_t,&T2_t,&edensG_t) != 4){TableIO::short_table(tablename.str(),row,expected_rows);}
        row++;
        if(i1==0 && i2==0){eta_tab[iY]=y_t;}
        T1Grid[NX*i2+i1]=T1_t;
        T2Grid[NX*i2+i1]=T2_t;
        etau0_g[NX*i2+i1]=edensG_t;
      }
    }
    for (int i1 = 0; i1 < NX; i1++) {T1array[i1]=T1Grid[i1]; }
    for (int i2 = 0; i2 < NY; i2++) {T2array[i2]=T2Grid[NX*i2]; }
    Tmax_tab = std::min(Tmax_tab, std::min(T1array[NX-1], T2array[NY-1]));

    int nx = NX;
    int ny = NY;
    // Bicubic, not bilinear: hydrodynamics is driven by de/dr, which is
    // de/dT1 * dT1/dr + de/dT2 * dT2/dr, so the T1 and T2 derivatives of this
    // table are the radial gradient. Bilinear is only C0, which puts a step in
    // that gradient at every tabulated thickness.
    const gsl_interp2d_type *T= gsl_interp2d_bicubic;
    e_g_spl[iY] = gsl_spline2d_alloc(T, nx, ny);
    xaccEG[iY] = gsl_interp_accel_alloc();
    yaccEG[iY] = gsl_interp_accel_alloc();
    gsl_spline2d_init(e_g_spl[iY], T1array.data(), T2array.data(), etau0_g.data(), nx, ny);
  }
  TableIO::assert_at_end(table,tablename.str(),expected_rows);
  fclose(table);
  // test_f.close();
  return is_read;
}

bool Charges::read_in_nK_quark(int k, QuarkID qid){


  bool is_read=true;
  std::ostringstream tablename;
  tablename << path_to_set <<"/"<< get_quark_construction_file(k,qid) ;

  FILE *table = TableIO::open_or_exit(tablename.str());
  const long expected_rows = long(NETA)*long(NX);
  long row = 0;
  double y_t,T_t,nk_12_q,nk_21_q,nk_12_qbar,nk_21_qbar;

  std::vector<double> Yarray(NETA);
  std::vector<double> Tarray(NX);
  std::vector<std::vector<double>> Nk_t(NQComp, std::vector<double>(NX*NETA));

  for (int iY=0; iY < NETA; iY++)
  {
    for (int i1=0; i1 < NX; i1++)
    {
        if (fscanf(table,"%lf %lf %lf %lf %lf %lf", &y_t,&T_t,&nk_12_q,&nk_12_qbar,&nk_21_q,&nk_21_qbar) != 6){TableIO::short_table(tablename.str(),row,expected_rows);}
        row++;
        if(iY==0){Tarray[i1]=T_t;};
        if(i1==0){Yarray[iY]=y_t;};

        Nk_t[0][NETA*i1+iY]=nk_12_q;
        Nk_t[1][NETA*i1+iY]=nk_12_qbar;
        Nk_t[2][NETA*i1+iY]=nk_21_q;
        Nk_t[3][NETA*i1+iY]=nk_21_qbar;
    }
  }
  TableIO::assert_at_end(table,tablename.str(),expected_rows);
  fclose(table);

  int neta = NETA;
  int nx = NX;

  Tmax_tab = std::min(Tmax_tab, Tarray[NX-1]);
  for (int ik = 0; ik < NQComp; ik++) {
    // Bicubic for the same reason as the gluon table: this spline's two
    // coordinates are eta and thickness, and bilinear interpolation would put a
    // step in both the longitudinal and the radial derivative of the quark
    // densities at every node. These tables dominate the conserved charges.
    const gsl_interp2d_type *T= gsl_interp2d_bicubic;
    if(k==0){
      if(qid==QuarkID::u){
        N0u_spl[ik] = gsl_spline2d_alloc(T, neta, nx);
        xaccN0u[ik] = gsl_interp_accel_alloc();yaccN0u[ik] = gsl_interp_accel_alloc();
        gsl_spline2d_init(N0u_spl[ik], Yarray.data(), Tarray.data(), Nk_t[ik].data(),neta, nx);
      }else if(qid==QuarkID::d){
        N0d_spl[ik] = gsl_spline2d_alloc(T, neta, nx);
        xaccN0d[ik] = gsl_interp_accel_alloc();yaccN0d[ik] = gsl_interp_accel_alloc();
        gsl_spline2d_init(N0d_spl[ik], Yarray.data(), Tarray.data(), Nk_t[ik].data(),neta, nx);
      }else if(qid==QuarkID::s){
        N0s_spl[ik] = gsl_spline2d_alloc(T, neta, nx);
        xaccN0s[ik] = gsl_interp_accel_alloc();yaccN0s[ik] = gsl_interp_accel_alloc();
        gsl_spline2d_init(N0s_spl[ik], Yarray.data(), Tarray.data(), Nk_t[ik].data(),neta, nx);
      }
    }else if(k==1){
      if(qid==QuarkID::u){
        N1u_spl[ik] = gsl_spline2d_alloc(T, neta, nx);
        xaccN1u[ik] = gsl_interp_accel_alloc();yaccN1u[ik] = gsl_interp_accel_alloc();
        gsl_spline2d_init(N1u_spl[ik], Yarray.data(), Tarray.data(), Nk_t[ik].data(),neta, nx);
      }else if(qid==QuarkID::d){
        N1d_spl[ik] = gsl_spline2d_alloc(T, neta, nx);
        xaccN1d[ik] = gsl_interp_accel_alloc();yaccN1d[ik] = gsl_interp_accel_alloc();
        gsl_spline2d_init(N1d_spl[ik], Yarray.data(), Tarray.data(), Nk_t[ik].data(),neta, nx);
      }else if(qid==QuarkID::s){
        N1s_spl[ik] = gsl_spline2d_alloc(T, neta, nx);
        xaccN1s[ik] = gsl_interp_accel_alloc();yaccN1s[ik] = gsl_interp_accel_alloc();
        gsl_spline2d_init(N1s_spl[ik], Yarray.data(), Tarray.data(), Nk_t[ik].data(),neta, nx);
      }
    }



  }
  return is_read;
}


////// Evaluate


void Charges::assert_T_in_range(double T, int which, const char * caller){
  // Below the table range the charges are extrapolated (see lowT), so a negative thickness is an error.
  // Above the table range, up to highT_limit*TMax, they are extrapolated with a power law (see highT):
  // hotspots with thickness fluctuations reach T slightly above TMax in rare cells. Far above it, the
  // extrapolation is not trusted and the thickness more likely points to a bug, so the run stops.
  if( T < 0.0 ){
    std::cerr<<"\n[ Charges::FATAL ] "<<caller<<": thickness T"<<which<<" = "<<T
             <<" is negative, which points to a bug upstream.\n"<<std::endl;
    exit(EXIT_FAILURE);
  }
  if( T > highT_limit*Tmax_tab ){
    std::cerr<<"\n[ Charges::FATAL ] "<<caller<<": thickness T"<<which<<" = "<<T
             <<" exceeds "<<highT_limit<<" x the tabulated TMax = "<<Tmax_tab<<".\n"
             <<"  Charges are extrapolated above TMax only up to that limit.\n"
             <<"  Raise 'Thickness: TMax' above "<<T<<" (leave margin) and regenerate the tables.\n"
             <<std::endl;
    exit(EXIT_FAILURE);
  }
  if( T > Tmax_tab && !T_high_warned.exchange(true) ){
    std::cerr<<"[ Charges::WARNING ] "<<caller<<": thickness T"<<which<<" = "<<T
             <<" above the tabulated TMax = "<<Tmax_tab<<"; extrapolated with a power law in T"
             <<" (fitted between 0.9 TMax and TMax). Printed once per run.\n";
  }
}

double Charges::clamp_eta_to_table(double eta, const char * caller){
  // Checked against the tabulated range, which is what bounds validity; the
  // run's own range may differ.
  // Round-off is tolerated and clamped: the run grid eta = i*dETA + ETAMIN can land a few ulp past the last
  // table node (e.g. -10 + 100*0.2 = 10.000000000000002 when the compiler fuses it into an FMA, as clang does
  // on arm64), and the quark splines (gsl_spline2d_eval in eta) reject any point outside the table.
  const double emin = config_set.get_ETAMIN(), emax = config_set.get_ETAMAX();
  const double tol = 1e-9*(emax - emin);
  if( eta < emin - tol || eta > emax + tol ){
    std::cerr<<"\n[ Charges::FATAL ] "<<caller<<": eta = "<<eta
             <<" is outside the tabulated range ["<<config_set.get_ETAMIN()
             <<", "<<config_set.get_ETAMAX()<<"].\n"
             <<"  Widen 'Grid: ETA_RANGE' and regenerate the tables.\n"<<std::endl;
    exit(EXIT_FAILURE);
  }
  return std::min(std::max(eta, emin), emax);
}

// Below safe_Tmin the table is read at safe_Tmin (lowT clamps the argument) and
// scaled by a power law, (T/Tsafe)^p, with p fitted on the table between Tsafe
// and 2 Tsafe for the same eta and partner thickness (lowT_factor). The tables
// are close to power laws in T at small T (the MV-Log local power is constant to
// a few % for T = 0.1-0.8 and not 1, e.g. p = 0.75 at eta = 0), so a linear
// scaling would be off there. Where a table value is not positive (e.g. the
// q - qbar columns) p = 1, i.e. linear scaling.
// The power law is used only down to T_lin_low; below it the charges go to zero
// linearly in T (dilute limit), continuously at T_lin_low. Without this, a local
// power p close to 0 (forward eta) would keep the charge finite at T -> 0.
static constexpr double T_lin_low = 0.01;   // fm^-2
// Below T_cut (config TCut, default 1e-3 fm^-2) in either nucleus every charge is set to 0: all of them vanish
// as T1 -> 0 or T2 -> 0 (gluons need both dipoles; quarks of one nucleus need its valence density and the
// other nucleus to scatter on). Gaussian nucleons never give T = 0, so without the cut the whole dilute
// grid (most of a pp event) goes through the low-T branch above at several table calls per cell.

static inline double lowT(double T, double Tsafe){ return (T < Tsafe) ? Tsafe : T; }

// Above the last tabulated thickness Tm the table is read at Tm (clampT) and scaled by (T/Tm)^p, p fitted on the
// table between highT_ref*Tm and Tm for the same eta and partner thickness (highT_factor); p = 1 where a table value
// is not positive. The local power changes slowly near Tm: inside the MV_Fit / IP-Sat 5020 tables a law fitted on
// T = 24-27 gives E(30) to 0.04-0.45 % (eta = 0), so T a few % above Tm is good to ~1e-4. Fitting on Tm/2-Tm instead
// would overestimate p by up to 0.12 (IP-Sat). Rare (hotspots + thickness fluctuations, T a few % above Tm), and limited to T <= highT_limit*Tm by
// assert_T_in_range. With both T1 and T2 above Tm the two factors multiply (exact for a product of power laws).
static inline double clampT(double T, double Tsafe, double Tm){ return (T > Tm) ? Tm : lowT(T, Tsafe); }

static constexpr double highT_ref = 0.9;

static inline double highT_factor(double T, double Tm, double f_top, double f_ref){
  if(T <= Tm){ return 1.0; }
  double p = 1.0;
  if(f_top > 0.0 && f_ref > 0.0){ p = log(f_top/f_ref)/log(1.0/highT_ref); }
  return pow(T/Tm, p);
}

static inline double lowT_factor(double T, double Tsafe, double f_lo, double f_hi){
  if(T >= Tsafe){ return 1.0; }
  double p = 1.0;
  if(f_lo > 0.0 && f_hi > 0.0){ p = log(f_hi/f_lo)/log(2.0); }
  const double Tl = (T_lin_low < Tsafe) ? T_lin_low : Tsafe;
  if(T >= Tl){ return pow(T/Tsafe, p); }
  return pow(Tl/Tsafe, p) * (T/Tl);
}

double Charges::gluon_energy(double eta, double T1, double T2){
  assert_T_in_range(T1, 1, "gluon_energy");
  assert_T_in_range(T2, 2, "gluon_energy");
  if(T1 < T_cut || T2 < T_cut){ return 0.0; }
  eta = clamp_eta_to_table(eta, "gluon_energy");
  const double Ts = safe_Tmin;
  const double Tm = Tmax_tab;
  const double T1c = clampT(T1, Ts, Tm);
  const double T2c = clampT(T2, Ts, Tm);

  // Table value at (T1c, T2c), interpolated in eta.
  auto E = [&](double T1c, double T2c){
    int iETA;
    double ETA1,ETA2;
    double tmp1,tmp2;

    // Locate the tabulated interval by searching the table's own rapidity
    // nodes, so the run's eta grid does not have to match the table's.
    {
      int lo=0, hi=NETA-1;
      if(eta <= eta_tab[0]){ iETA = 0; }
      else if(eta >= eta_tab[NETA-1]){ iETA = NETA-2; }
      else{
        while(hi-lo > 1){ int mid=(lo+hi)/2; if(eta_tab[mid] <= eta){lo=mid;} else {hi=mid;} }
        iETA = lo;
      }
    }
    ETA1 = eta_tab[iETA];
    ETA2 = eta_tab[iETA+1];

    double s = (eta-ETA1)/(ETA2-ETA1);
    tmp1 = gsl_spline2d_eval(e_g_spl[iETA],T1c,T2c,xaccEG[iETA], yaccEG[iETA]);
    tmp2 = gsl_spline2d_eval(e_g_spl[iETA+1],T1c,T2c,xaccEG[iETA+1], yaccEG[iETA+1]);

    // Catmull-Rom in eta: the gluon table is one 2D spline per rapidity slice,
    // so this direction is interpolated by hand. Linear interpolation would put
    // a step in the eta derivative at every node. The end cells fall back to
    // linear.
    if(iETA >= 1 && iETA+2 <= NETA-1){
      double f0 = gsl_spline2d_eval(e_g_spl[iETA-1],T1c,T2c,xaccEG[iETA-1], yaccEG[iETA-1]);
      double f3 = gsl_spline2d_eval(e_g_spl[iETA+2],T1c,T2c,xaccEG[iETA+2], yaccEG[iETA+2]);
      return 0.5*( 2.0*tmp1
                 + (-f0 + tmp2)*s
                 + (2.0*f0 - 5.0*tmp1 + 4.0*tmp2 - f3)*s*s
                 + (-f0 + 3.0*tmp1 - 3.0*tmp2 + f3)*s*s*s );
    }
    return tmp1 + (tmp2-tmp1) * s ;
  };

  double val = E(T1c, T2c);
  if(T1 < Ts){ val *= lowT_factor(T1, Ts, E(Ts, T2c), E(2.0*Ts, T2c)); }
  if(T2 < Ts){ val *= lowT_factor(T2, Ts, E(T1c, Ts), E(T1c, 2.0*Ts)); }
  if(T1 > Tm){ val *= highT_factor(T1, Tm, E(Tm, T2c), E(highT_ref*Tm, T2c)); }
  if(T2 > Tm){ val *= highT_factor(T2, Tm, E(T1c, Tm), E(T1c, highT_ref*Tm)); }
  return val;
}

double Charges::quark_energy(double eta, double T1, double T2){
  assert_T_in_range(T1, 1, "quark_energy");
  assert_T_in_range(T2, 2, "quark_energy");
  if(T1 < T_cut || T2 < T_cut){ return 0.0; }
  eta = clamp_eta_to_table(eta, "quark_energy");
  const double Ts = safe_Tmin;
  const double Tm = Tmax_tab;
  const double T1c = clampT(T1, Ts, Tm);
  const double T2c = clampT(T2, Ts, Tm);
  // Spline in (eta, target thickness), with the power-law factor below Ts.
  auto Q = [&](gsl_spline2d * sp, gsl_interp_accel * xa, gsl_interp_accel * ya, double T, double Tc){
    double v = gsl_spline2d_eval(sp,eta,Tc,xa,ya);
    if(T < Ts){ v *= lowT_factor(T, Ts, v, gsl_spline2d_eval(sp,eta,2.0*Ts,xa,ya)); }
    if(T > Tm){ v *= highT_factor(T, Tm, v, gsl_spline2d_eval(sp,eta,highT_ref*Tm,xa,ya)); }
    return v;
  };
  {

    double TEMP=0;
    // U QUARK
    TEMP += T1*Q(N1u_spl[0],xaccN1u[0],yaccN1u[0],T2,T2c); // 12 u
    TEMP += T1*Q(N1u_spl[1],xaccN1u[1],yaccN1u[1],T2,T2c); // 12 ubar
    TEMP += T2*Q(N1u_spl[2],xaccN1u[2],yaccN1u[2],T1,T1c); // 21 u
    TEMP += T2*Q(N1u_spl[3],xaccN1u[3],yaccN1u[3],T1,T1c); // 21 ubar
    // D QUARK
    TEMP += T1*Q(N1d_spl[0],xaccN1d[0],yaccN1d[0],T2,T2c); // 12 d
    TEMP += T1*Q(N1d_spl[1],xaccN1d[1],yaccN1d[1],T2,T2c); // 12 dbar
    TEMP += T2*Q(N1d_spl[2],xaccN1d[2],yaccN1d[2],T1,T1c); // 21 d
    TEMP += T2*Q(N1d_spl[3],xaccN1d[3],yaccN1d[3],T1,T1c); // 21 dbar
    // S QUARK
    TEMP += T1*Q(N1s_spl[0],xaccN1s[0],yaccN1s[0],T2,T2c); // 12 s
    TEMP += T1*Q(N1s_spl[1],xaccN1s[1],yaccN1s[1],T2,T2c); // 12 sbar
    TEMP += T2*Q(N1s_spl[2],xaccN1s[2],yaccN1s[2],T1,T1c); // 21 s
    TEMP += T2*Q(N1s_spl[3],xaccN1s[3],yaccN1s[3],T1,T1c); // 21 sbar

    return TEMP ;
  }
}

double Charges::u_density(double eta, double T1p,double T1n, double T2p, double T2n){
  // TO conserve charges, we apply isospin symmetry
  // meaning ->  p:u -> n:d. Therefore, for the u density
  // n_u = n_u(Tp)+n_d(Tn)
  double T1 = T1p + T1n;
  double T2 = T2p + T2n;

  if(T1 < T_cut || T2 < T_cut){ return 0.0; }
  assert_T_in_range(T1, 1, "u_density");
  assert_T_in_range(T2, 2, "u_density");
  eta = clamp_eta_to_table(eta, "u_density");
  const double Ts = safe_Tmin;
  const double Tm = Tmax_tab;
  const double T1c = clampT(T1, Ts, Tm);
  const double T2c = clampT(T2, Ts, Tm);
  // Spline in (eta, target thickness), with the power-law factor below Ts.
  auto Q = [&](gsl_spline2d * sp, gsl_interp_accel * xa, gsl_interp_accel * ya, double T, double Tc){
    double v = gsl_spline2d_eval(sp,eta,Tc,xa,ya);
    if(T < Ts){ v *= lowT_factor(T, Ts, v, gsl_spline2d_eval(sp,eta,2.0*Ts,xa,ya)); }
    if(T > Tm){ v *= highT_factor(T, Tm, v, gsl_spline2d_eval(sp,eta,highT_ref*Tm,xa,ya)); }
    return v;
  };
  {

    double TEMP=0;
    // U QUARK - p
    TEMP += T1p*Q(N0u_spl[0],xaccN0u[0],yaccN0u[0],T2,T2c); // 12 u
    TEMP -= T1p*Q(N0u_spl[1],xaccN0u[1],yaccN0u[1],T2,T2c); // 12 ubar
    TEMP += T2p*Q(N0u_spl[2],xaccN0u[2],yaccN0u[2],T1,T1c); // 21 u
    TEMP -= T2p*Q(N0u_spl[3],xaccN0u[3],yaccN0u[3],T1,T1c); // 21 ubar

    // D QUARK - n
    TEMP += T1n*Q(N0d_spl[0],xaccN0d[0],yaccN0d[0],T2,T2c); // 12 u
    TEMP -= T1n*Q(N0d_spl[1],xaccN0d[1],yaccN0d[1],T2,T2c); // 12 ubar
    TEMP += T2n*Q(N0d_spl[2],xaccN0d[2],yaccN0d[2],T1,T1c); // 21 u
    TEMP -= T2n*Q(N0d_spl[3],xaccN0d[3],yaccN0d[3],T1,T1c); // 21 ubar

    return TEMP ;
  }
}

double Charges::d_density(double eta, double T1p,double T1n, double T2p, double T2n){
  // TO conserve charges, we apply isospin symmetry
  // meaning ->  p:d -> n:u. Therefore, for the d density
  // n_d = n_d(Tp)+n_u(Tn)
  double T1 = T1p + T1n;
  double T2 = T2p + T2n;

  if(T1 < T_cut || T2 < T_cut){ return 0.0; }
  assert_T_in_range(T1, 1, "d_density");
  assert_T_in_range(T2, 2, "d_density");
  eta = clamp_eta_to_table(eta, "d_density");
  const double Ts = safe_Tmin;
  const double Tm = Tmax_tab;
  const double T1c = clampT(T1, Ts, Tm);
  const double T2c = clampT(T2, Ts, Tm);
  // Spline in (eta, target thickness), with the power-law factor below Ts.
  auto Q = [&](gsl_spline2d * sp, gsl_interp_accel * xa, gsl_interp_accel * ya, double T, double Tc){
    double v = gsl_spline2d_eval(sp,eta,Tc,xa,ya);
    if(T < Ts){ v *= lowT_factor(T, Ts, v, gsl_spline2d_eval(sp,eta,2.0*Ts,xa,ya)); }
    if(T > Tm){ v *= highT_factor(T, Tm, v, gsl_spline2d_eval(sp,eta,highT_ref*Tm,xa,ya)); }
    return v;
  };
  {

    double TEMP=0;
    // U QUARK - n
    TEMP += T1n*Q(N0u_spl[0],xaccN0u[0],yaccN0u[0],T2,T2c); // 12 u
    TEMP -= T1n*Q(N0u_spl[1],xaccN0u[1],yaccN0u[1],T2,T2c); // 12 ubar
    TEMP += T2n*Q(N0u_spl[2],xaccN0u[2],yaccN0u[2],T1,T1c); // 21 u
    TEMP -= T2n*Q(N0u_spl[3],xaccN0u[3],yaccN0u[3],T1,T1c); // 21 ubar

    // D QUARK - p
    TEMP += T1p*Q(N0d_spl[0],xaccN0d[0],yaccN0d[0],T2,T2c); // 12 u
    TEMP -= T1p*Q(N0d_spl[1],xaccN0d[1],yaccN0d[1],T2,T2c); // 12 ubar
    TEMP += T2p*Q(N0d_spl[2],xaccN0d[2],yaccN0d[2],T1,T1c); // 21 u
    TEMP -= T2p*Q(N0d_spl[3],xaccN0d[3],yaccN0d[3],T1,T1c); // 21 ubar

    return TEMP ;
  }
}

double Charges::s_density(double eta, double T1, double T2){
  assert_T_in_range(T1, 1, "s_density");
  assert_T_in_range(T2, 2, "s_density");
  if(T1 < T_cut || T2 < T_cut){ return 0.0; }
  eta = clamp_eta_to_table(eta, "s_density");
  const double Ts = safe_Tmin;
  const double Tm = Tmax_tab;
  const double T1c = clampT(T1, Ts, Tm);
  const double T2c = clampT(T2, Ts, Tm);
  // Spline in (eta, target thickness), with the power-law factor below Ts.
  auto Q = [&](gsl_spline2d * sp, gsl_interp_accel * xa, gsl_interp_accel * ya, double T, double Tc){
    double v = gsl_spline2d_eval(sp,eta,Tc,xa,ya);
    if(T < Ts){ v *= lowT_factor(T, Ts, v, gsl_spline2d_eval(sp,eta,2.0*Ts,xa,ya)); }
    if(T > Tm){ v *= highT_factor(T, Tm, v, gsl_spline2d_eval(sp,eta,highT_ref*Tm,xa,ya)); }
    return v;
  };
  {
    double TEMP=0;
    // S QUARK
    TEMP += T1*Q(N0s_spl[0],xaccN0s[0],yaccN0s[0],T2,T2c); // 12 s
    TEMP -= T1*Q(N0s_spl[1],xaccN0s[1],yaccN0s[1],T2,T2c); // 12 sbar
    TEMP += T2*Q(N0s_spl[2],xaccN0s[2],yaccN0s[2],T1,T1c); // 21 s
    TEMP -= T2*Q(N0s_spl[3],xaccN0s[3],yaccN0s[3],T1,T1c); // 21 sbar

    return TEMP ;
  }
}

std::string Charges::get_quark_construction_file(int k, QuarkID qid){
  std::ofstream quark_name_f;
  std::ostringstream quark_name;

  quark_name << "quark_construction_n"<< k;
  if(qid==QuarkID::u){quark_name <<"_u.dat";}
  else if(qid==QuarkID::d){quark_name <<"_d.dat";}
  else if(qid==QuarkID::s){quark_name <<"_s.dat";}

  return quark_name.str();
}


void Charges::dump_charges(double T1,double T2){
  std::ofstream density_f;
  std::ostringstream densityname;
  densityname << path_to_set <<"/charges_dump_T1_"<< T1<< "_T2_"<< T2<<".dat";
	density_f.open(densityname.str());

	for (int iy = 0; iy < config.get_NETA(); iy++) {
		double y_t = iy*config.get_dETA() + config.get_ETAMIN();
		// density_f<< std::endl;
    density_f<<y_t<< "\t"<<gluon_energy(y_t, T1,T2);
    density_f<< "\t"<<quark_energy(y_t, T1,T2);
    density_f<< "\t"<<u_density(y_t, T1,0, T2, 0);
    density_f<< "\t"<<d_density(y_t, T1,0, T2, 0);
    density_f<< "\t"<<s_density(y_t, T1,T2)<< std::endl;
	}
 	density_f.close();
}


void Charges::dump_charges_eta(double eta ){
  std::ofstream density_f;
  std::ostringstream densityname;
  densityname << path_to_set <<"/charges_dump_eta_"<< eta <<".dat";
	density_f.open(densityname.str());

  double Tmax_t=8.;
  double Tmin_t=0;
  double dT_t= (Tmax_t-Tmin_t)/(double(NX) - 1.);
  for (int i1 = 0; i1 < NX; i1++) {
    double T1= i1*dT_t + Tmin_t;
    for (int i2 = 0; i2 < NY; i2++) {
      double T2= i2*dT_t + Tmin_t;
      density_f<<T1<< "\t"<<T2<< "\t"<<gluon_energy(eta, T1,T2);
      density_f<< "\t"<<quark_energy(eta, T1,T2);
      density_f<< "\t"<<u_density(eta, T1,0,T2,0);
      density_f<< "\t"<<d_density(eta, T1,0,T2,0);
      density_f<< "\t"<<s_density(eta, T1,T2)<< std::endl;
    }
  }

 	density_f.close();
}

void Charges::set_output_tests(){
  dump_charges(1,1);
  dump_charges(1,4);
  dump_charges(4,4);
  dump_charges(2,2);

  dump_charges_eta(0);
  // These force every table to span |eta| >= 7 whatever the run grid is.
  //dump_charges_eta(-7);
  //dump_charges_eta(-3);
  dump_charges_eta(-1);
  //dump_charges_eta(3);
  //dump_charges_eta(7);
  dump_charges_eta(1);
  
  if(config.get_Verbose()>VerboseLevel::None){std::cout<< "[ Charges ] Charge test files written out" << std::endl;}

}
