# RTL and testbench source list, in compile order.
# Paths are relative to the tr_accelerator directory. '#' starts a comment.

# --- Design ---
hdl/tr_pkg.vhd
hdl/tr_ram.vhd
hdl/twiddle_rom.vhd
hdl/qam_mapper.vhd
hdl/ifft_core.vhd
hdl/re_mapper.vhd
hdl/cp_inserter.vhd
hdl/tr_ctrl.vhd
hdl/tr_regs.vhd
hdl/tr_accel_top.vhd

# --- Testbenches ---
sim/tb_qam.vhd
sim/tb_cp.vhd
sim/tb_ifft.vhd
sim/tb_tr_accel.vhd
