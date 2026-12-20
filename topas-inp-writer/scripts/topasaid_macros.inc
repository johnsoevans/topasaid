' This file will be overwritten on every TopasAId update - don't edit it yourself.
'
' topasaid_macros.inc -- TOPAS macros used by the topas-inp-writer skill (TopasAId).
' The TopasAId install in topas-editor copies it to the TOPAS folder and adds
' "#include topasaid_macros.inc" to local.inc, so every .inp can call these
' macros without its own #include. Defining a macro twice stops TOPAS, so an
' .inp must not also #include a copy of these macros.

' --- Rietveld_Plot_: one .riet text file per xdd for scripts/topasaid_plotter.py
' Inside each xdd:              Rietveld_Plot_Pattern("plot/<stem>.riet")
' Inside each phase of that xdd, the call named after its phase keyword:
'    str                        Rietveld_Plot_Str("plot/<stem>.riet")
'    hkl_Is                     Rietveld_Plot_hkl("plot/<stem>.riet")
'    xo_Is, d_Is (no cell)      Rietveld_Plot_Phase("plot/<stem>.riet")
' Rietveld_Plot_Str = Rietveld_Plot_Phase + space group, cell, volume, cell mass,
' density and R_Bragg. Rietveld_Plot_hkl writes the same block (lower-case hkl,
' as in topas.inc's Out_cf_hkl); in an hkl_Is phase cell mass and density are 0.
' Rietveld_Plot_Phase works in any phase.
' Give every call of one xdd the same file, and each xdd its own file.
' Rietveld_Plot_Pattern starts (truncates) the file; each phase call appends a
' phase block, so the .riet holds everything the plotter needs, without the .inp.
' The file name must be a literal string. The output folder must exist.
' The plotter computes the background as Ycalc - sum(phase contributions).
' Phases without a weight percent (hkl_Is etc.) report 0.
' The "# RP_Pattern" / "# RP_Phase" block markers written into the .riet are
' the file format: keep them as they are.

' Pattern block: fit statistics, wavelength (Lam), then X Yobs Ycalc weighting
' (weighting = 1/sigma^2 as used by TOPAS)
macro Rietveld_Plot_Pattern(file)
{
   out file
      Out_String("# riet 1\n")
      Out_String("# RP_Pattern profile\n")
      Out(Get(r_wp), "# r_wp %.6f\n")
      Out(Get(r_exp), "# r_exp %.6f\n")
      Out(Get(r_p), "# r_p %.6f\n")
      Out(Get(gof),  "# gof %.6f\n")
      Out(Get(number_independent_parameters), "# n_parameters %.0f\n")
      Out(Lam, "# wavelength %.6f\n")
      Out_String("# X Yobs Ycalc weighting\n")
   xdd_out file append load out_record out_fmt out_eqn
   {
      "%.6f"    = X;
      " %.8g"   = Yobs;
      " %.8g"   = Ycalc;
      " %.8g\n" = Get(weighting);
   }
}

' Phase block, appended: name, wt%, scale, phase profile, reflection list
macro Rietveld_Plot_Phase(file)
{
   out file append
      Out_String("# RP_Phase phase\n")
      Out(Get(phase_name), "# phase_name %s\n")
      Out(Get(weight_percent), "# weight_percent %.6f\n")
      Out(Error(Get(weight_percent)), "# weight_percent_esd %.6f\n")
      Out(Get(scale), "# scale %.10g\n")
      Out_String("# profile: X phase_ycalc\n")
   phase_out_X file append load out_record out_fmt out_eqn
   {
      "%.6f"    = X;
      " %.8g\n" = Get(phase_ycalc);
   }
   out file append
      Out_String("# reflections: H K L M D Xo I_after_scale_pks I_no_scale_pks\n")
   phase_out file append load out_record out_fmt out_eqn
   {
      "%4.0f"    = H;
      " %4.0f"   = K;
      " %4.0f"   = L;
      " %4.0f"   = M;
      " %.6f"    = D_spacing;
      " %.6f"    = Xo;
      " %.8g"    = I_after_scale_pks;
      " %.8g\n"  = I_no_scale_pks;
   }
}

' Rietveld_Plot_Phase + space group, cell (with esds), volume, cell mass (g/mol),
' density (g/cm3, as cif.inc) and R_Bragg: phases with a cell (str, hkl_Is)
macro Rietveld_Plot_Str(file)
{
   Rietveld_Plot_Phase(file)
   out file append
      Out(Get(sp_grp_char), "# space_group %s\n")
      Out(Get(a),  "# a %.6f\n")
      Out(Error(Get(a)),  "# a_esd %.6f\n")
      Out(Get(b),  "# b %.6f\n")
      Out(Error(Get(b)),  "# b_esd %.6f\n")
      Out(Get(c),  "# c %.6f\n")
      Out(Error(Get(c)),  "# c_esd %.6f\n")
      Out(Get(al), "# al %.6f\n")
      Out(Error(Get(al)), "# al_esd %.6f\n")
      Out(Get(be), "# be %.6f\n")
      Out(Error(Get(be)), "# be_esd %.6f\n")
      Out(Get(ga), "# ga %.6f\n")
      Out(Error(Get(ga)), "# ga_esd %.6f\n")
      Out(Get(cell_volume), "# volume %.6f\n")
      Out(Error(Get(cell_volume)), "# volume_esd %.6f\n")
      Out(Get(cell_mass), "# cell_mass %.6f\n")
      Out(1.6605402 Get(cell_mass) / Get(cell_volume), "# density %.6f\n")
      Out(Get(r_bragg), "# r_bragg %.6f\n")
}

' The same block, named for hkl_Is phases (Pawley, Le Bail)
macro Rietveld_Plot_hkl(file) { Rietveld_Plot_Str(file) }

' --- Older names, kept so existing .inp files still run ---------------------
' RP_Cell (hkl_Is) and RP_Str (str) now both write the Rietveld_Plot_Str block.
macro RP_Pattern(file) { Rietveld_Plot_Pattern(file) }
macro RP_Phase(file)   { Rietveld_Plot_Phase(file) }
macro RP_Cell(file)    { Rietveld_Plot_hkl(file) }
macro RP_Str(file)     { Rietveld_Plot_Str(file) }
