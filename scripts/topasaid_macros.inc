' This file will be overwritten on every TopasAId update - don't edit it yourself.
'
' topasaid_macros.inc -- TOPAS macros used by the topas-inp-writer skill (TopasAId).
' The TopasAId install in topas-editor copies it to the TOPAS folder and adds
' "#include topasaid_macros.inc" to local.inc, so every .inp can call these
' macros without its own #include. Defining a macro twice stops TOPAS, so an
' .inp must not also #include a copy of these macros.
'
' Macro names carry a prefix per feature (RP_ = Rietveld plot output).

' --- RP_: one .riet text file per xdd for scripts/plot_rietveld.py ----------
' Inside each xdd:              RP_Pattern("plot/<stem>.riet")
' Inside each phase of that xdd, one call by phase type:
'    str                        RP_Str("plot/<stem>.riet")    (RP_Cell + cell mass, density, r_bragg)
'    hkl_Is                     RP_Cell("plot/<stem>.riet")   (RP_Phase + space group, cell, volume)
'    xo_Is, d_Is (no cell)      RP_Phase("plot/<stem>.riet")
' RP_Phase works in any phase (older .inp files use it everywhere).
' Give every RP_ call of one xdd the same file, and each xdd its own file.
' RP_Pattern starts (truncates) the file; each phase call appends a phase block,
' so the .riet holds everything the plotter needs, without the .inp.
' The file name must be a literal string. The output folder must exist.
' The plotter computes the background as Ycalc - sum(phase contributions).
' Phases without a weight percent (hkl_Is etc.) report 0.

' Pattern block: fit statistics, wavelength (Lam), then X Yobs Ycalc weighting
' (weighting = 1/sigma^2 as used by TOPAS)
macro RP_Pattern(file)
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
macro RP_Phase(file)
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

' RP_Phase + space group, cell (with esds) and volume: phases with a cell (hkl_Is, str)
macro RP_Cell(file)
{
   RP_Phase(file)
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
}

' RP_Cell + cell mass (g/mol), density (g/cm3, as cif.inc) and R_Bragg: str phases
macro RP_Str(file)
{
   RP_Cell(file)
   out file append
      Out(Get(cell_mass), "# cell_mass %.6f\n")
      Out(1.6605402 Get(cell_mass) / Get(cell_volume), "# density %.6f\n")
      Out(Get(r_bragg), "# r_bragg %.6f\n")
}
