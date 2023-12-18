### AM3 GUI - Gaëtan Fichet de Clairfontaine ###
import sys
import os
import time
sys.path.append('/home/gaetan/.local/lib/python3.10/site-packages')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_gtk3agg import FigureCanvasGTK3Agg as FigureCanvas
import numpy as np
import astropy.units as u
from astropy.constants import codata2010 as const
from astropy.cosmology import FlatLambdaCDM
cosmo = FlatLambdaCDM(H0=70, Om0=0.3)
import seaborn as sns
import gi
from gi.repository import GLib
gi.require_version('Vte', '2.91')
gi.require_version('Gtk', '3.0')
from gi.repository import Gtk, Vte, Gdk
from gi.repository import GdkPixbuf

class GUI(Gtk.Window):
    def __init__(self):
        super().__init__(title="AM3 GUI")
        self.set_border_width(10)
        self.set_default_size(1000, 1000)

        display = Gdk.Display.get_default()
        monitor = display.get_primary_monitor()
        geometry = monitor.get_geometry()
        window_width = geometry.width

        directory = os.getcwd()
        logo_path = os.path.join(directory, "logo.png")

        icon_pixbuf = GdkPixbuf.Pixbuf.new_from_file(logo_path)
        self.set_icon(icon_pixbuf)

        self.running_threads = []

        self.connect('delete-event', self.cleanup)

        self.notebook = Gtk.Notebook()
        self.add(self.notebook)

        # First Tab - Parameters
        parameters_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=5)
        parameters_grid = Gtk.Grid()
        parameters_box.pack_start(parameters_grid, True, True, 0)

        #rblob
        label_rblob = Gtk.Label()
        label_rblob.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">R\'<sub>blob</sub></span>')
        self.rblob_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 16, 18, 0.01)
        self.rblob_scale.set_value(np.log10(4.62e+16))
        slider_size = int(window_width * 0.39)
        self.rblob_scale.set_size_request(slider_size, -1)

        # magfield
        label_magfield = Gtk.Label()
        label_magfield.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">B\'</span>')
        self.magfield_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, -3, 2, 0.01)
        self.magfield_scale.set_value(np.log10(0.783))

        # egammamin
        label_egammamin = Gtk.Label()
        label_egammamin.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">γ\'<sub>e, min</sub></span>')
        self.egammamin_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 3, 0.01)
        self.egammamin_scale.set_value(np.log10(21.6))

        # egammamax
        label_egammamax = Gtk.Label()
        label_egammamax.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">γ\'<sub>e, max</sub></span>')
        self.egammamax_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 3, 8, 0.01)
        self.egammamax_scale.set_value(np.log10(7.36e+3))

        ########################################

        self.egammamin_scale.connect("value-changed", lambda w: self.on_value_changed(w, self.egammamin_scale))
        self.egammamax_scale.connect("value-changed", lambda w: self.on_value_changed(w, self.egammamax_scale))

        # eindex
        label_eindex = Gtk.Label()
        label_eindex.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">p<sub>e</sub></span>')
        self.eindex_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 3, 0.01)
        self.eindex_scale.set_value(2.02)

        ########################################

        self.eindex_scale.connect("value-changed", lambda w: self.on_value_changed(w, self.eindex_scale))

        # elum
        label_elum = Gtk.Label()
        label_elum.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">L\'<sub>e</sub></span>')
        self.elum_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 40, 50, 0.01)
        self.elum_scale.set_value(np.log10(1.84e+41))

        # pgammamin
        label_pgammamin = Gtk.Label()
        label_pgammamin.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">γ\'<sub>p, min</sub></span>')
        self.pgammamin_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 2, 0.01)
        self.pgammamin_scale.set_value(2.0)

        # pgammamax
        label_pgammamax = Gtk.Label()
        label_pgammamax.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">γ\'<sub>p, max</sub></span>')
        self.pgammamax_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 4, 8, 0.01)
        self.pgammamax_scale.set_value(np.log10(2.0e+6))

        ########################################

        self.pgammamin_scale.connect("value-changed", lambda w: self.on_value_changed(w, self.pgammamin_scale))
        self.pgammamax_scale.connect("value-changed", lambda w: self.on_value_changed(w, self.pgammamax_scale))

        # pindex
        label_pindex = Gtk.Label()
        label_pindex.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">p<sub>p</sub></span>')
        self.pindex_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 1.0, 2.0, 0.01)
        self.pindex_scale.set_value(1.0)

        # plum
        label_plum = Gtk.Label()
        label_plum.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">L\'<sub>p</sub></span>')
        self.plum_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 41, 48, 0.01)
        self.plum_scale.set_value(np.log10(6.29e+43))

        # L_disk
        label_L_disk = Gtk.Label()
        label_L_disk.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">L\'<sub>disk</sub></span>')
        self.L_disk_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 41, 46, 0.01)
        self.L_disk_scale.set_value(45)

        # M_BH
        label_M_BH  = Gtk.Label()
        label_M_BH.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">M<sub>BH</sub></span>')
        self.M_BH_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 6, 10, 0.01)
        self.M_BH_scale.set_value(np.log10(6e+8))
        slider_size = int(window_width * 0.39)
        self.M_BH_scale.set_size_request(slider_size, -1)

        # T_torus
        label_T_torus = Gtk.Label()
        label_T_torus.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">T<sub>torus</sub></span>')
        self.T_torus_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 1, 3.11, 0.01)
        self.T_torus_scale.set_value(np.log10(500))

        # R BLR
        label_BLR_radius = Gtk.Label()
        label_BLR_radius.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">R<sub>BLR</sub></span>')
        self.BLR_radius_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 16, 18, 0.01)
        self.BLR_radius_scale.set_value(np.log10(9.87e+16))

        # R torus
        label_torus_radius = Gtk.Label()
        label_torus_radius.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">R<sub>torus</sub></span>')
        self.torus_radius_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 17, 19, 0.01)
        self.torus_radius_scale.set_value(np.log10(2.5e+18))

        # lorentz
        label_lorentz = Gtk.Label()
        label_lorentz.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">Γ</span>')
        self.lorentz_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 50, 0.01)
        self.lorentz_scale.set_value(17.6)

        # rdiss
        label_rdiss = Gtk.Label()
        label_rdiss.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">R<sub>diss</sub></span>')
        self.rdiss_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 16, 18, 0.01)
        self.rdiss_scale.set_value(np.log10(2.17e+17))

        self.rblob_scale.connect("value-changed", lambda w: self.on_value_changed(w, self.rblob_scale))
        self.rdiss_scale.connect("value-changed", lambda w: self.on_value_changed(w, self.rdiss_scale))

        # z
        label_z = Gtk.Label()
        label_z.set_markup('<span font_family="DejaVu Serif" font_desc="italic" size="14000">z</span>')
        self.z_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0.01, 2, 0.01)
        self.z_scale.set_value(0.19)

        # Add the scales to the grid

        label_source = Gtk.Label(label="Source parameters")
        parameters_grid.attach(label_source, 0, 0, 1, 1)  # Add the label

        parameters_grid.attach(label_rblob, 0, 1, 1, 1)
        parameters_grid.attach(self.rblob_scale, 1, 1, 1, 1)

        parameters_grid.attach(label_magfield, 0, 2, 1, 1)
        parameters_grid.attach(self.magfield_scale, 1, 2, 1, 1)

        parameters_grid.attach(label_lorentz, 0, 3, 1, 1)
        parameters_grid.attach(self.lorentz_scale, 1, 3, 1, 1)

        parameters_grid.attach(label_rdiss, 0, 4, 1, 1)
        parameters_grid.attach(self.rdiss_scale, 1, 4, 1, 1)

        parameters_grid.attach(label_z, 0, 5, 1, 1)
        parameters_grid.attach(self.z_scale, 1, 5, 1, 1)

        ### electron

        label_elec = Gtk.Label(label="Electron parameters")
        parameters_grid.attach(label_elec, 0, 6, 1, 1)  # Add the label

        parameters_grid.attach(label_egammamin, 0, 7, 1, 1)
        parameters_grid.attach(self.egammamin_scale, 1, 7, 1, 1)

        parameters_grid.attach(label_egammamax, 0, 8, 1, 1)
        parameters_grid.attach(self.egammamax_scale, 1, 8, 1, 1)

        parameters_grid.attach(label_eindex, 0, 9, 1, 1)
        parameters_grid.attach(self.eindex_scale, 1, 9, 1, 1)

        parameters_grid.attach(label_elum, 0, 10, 1, 1)
        parameters_grid.attach(self.elum_scale, 1, 10, 1, 1)

        ### proton

        label_prot = Gtk.Label(label="Proton parameters")
        parameters_grid.attach(label_prot, 0, 13, 1, 1)  # Add the label

        parameters_grid.attach(label_pgammamin, 0, 14, 1, 1)
        parameters_grid.attach(self.pgammamin_scale, 1, 14, 1, 1)

        parameters_grid.attach(label_pgammamax, 0, 15, 1, 1)
        parameters_grid.attach(self.pgammamax_scale, 1, 15, 1, 1)

        parameters_grid.attach(label_pindex, 0, 16, 1, 1)
        parameters_grid.attach(self.pindex_scale, 1, 16, 1, 1)

        parameters_grid.attach(label_plum, 0, 17, 1, 1)
        parameters_grid.attach(self.plum_scale, 1, 17, 1, 1)

        self.proton = True
        freeze_proton_checkbox = Gtk.CheckButton(label="Turn off protons.")
        freeze_proton_checkbox.connect("toggled", self.on_freeze_proton)
        parameters_grid.attach(freeze_proton_checkbox, 0, 18, 1, 1)

        ### external fields

        label_ext = Gtk.Label(label="External fields parameters")
        parameters_grid.attach(label_ext, 2, 0, 1, 1)  # Add the label

        parameters_grid.attach(label_M_BH, 2, 1, 1, 1)
        parameters_grid.attach(self.M_BH_scale, 3, 1, 1, 1)

        parameters_grid.attach(label_L_disk, 2, 2, 1, 1)
        parameters_grid.attach(self.L_disk_scale, 3, 2, 1, 1)

        parameters_grid.attach(label_T_torus, 2, 3, 1, 1)
        parameters_grid.attach(self.T_torus_scale, 3, 3, 1, 1)

        parameters_grid.attach(label_BLR_radius, 2, 4, 1, 1)
        parameters_grid.attach(self.BLR_radius_scale, 3, 4, 1, 1)

        parameters_grid.attach(label_torus_radius, 2, 5, 1, 1)
        parameters_grid.attach(self.torus_radius_scale, 3, 5, 1, 1)

        self.external_field = True
        freeze_ext_checkbox = Gtk.CheckButton(label="Turn off external fields.")
        freeze_ext_checkbox.connect("toggled", self.on_freeze_ext)
        parameters_grid.attach(freeze_ext_checkbox, 2, 6, 1, 1)

        ###########################################

        # Add a button to launch the shell script
        launch_button = Gtk.Button.new_with_label("Launch Shell Script")
        launch_button.connect("clicked", self.launch_shell_script)
        parameters_box.pack_start(launch_button, False, False, 0)

        # Add the parameters box to the notebook
        parameters_scrolled = Gtk.ScrolledWindow()
        parameters_scrolled.add(parameters_box)
        self.notebook.append_page(parameters_scrolled, Gtk.Label(label="Parameters input"))

        ############# TAB 2 ####################

        sh_file_directory = os.getcwd()

        self.terminal = Vte.Terminal()
        
        self.terminal.set_audible_bell(True)
        self.terminal.set_mouse_autohide(True)

        self.terminal.spawn_async(
            Vte.PtyFlags.DEFAULT,
            sh_file_directory,
            ["/bin/bash"],
            [],
            GLib.SpawnFlags.DO_NOT_REAP_CHILD,
            None,
            None,
            -1,
            None,
            self.on_terminal_spawned
        )

        self.terminal.connect("key-press-event", self.on_key_press)

        #self.terminal.connect("key-press-event", self.on_terminal_key_press_event)

        terminal_scrolled = Gtk.ScrolledWindow()
        terminal_scrolled.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        terminal_scrolled.add(self.terminal)

        self.notebook.append_page(terminal_scrolled, Gtk.Label(label="Terminal"))

        ###### TAB 3 : SED #################

        self.plot_tab = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=5)
        plot_grid = Gtk.Grid()

        plot_box = Gtk.Box()
        plot_box.set_size_request(800, 600)
        plot_box.pack_start(plot_grid, True, True, 0)

        self.plot_tab.pack_start(plot_box, True, True, 0)

        self.notebook.append_page(self.plot_tab, Gtk.Label(label="SED"))

        drawing_area = Gtk.DrawingArea()
        drawing_area.set_size_request(800, 600)
        plot_grid.attach(drawing_area, 0, 0, 1, 1)

        plot_button = Gtk.Button.new_with_label("Plot")
        plot_button.connect("clicked", lambda widget, drawing_area=drawing_area, plot_box=plot_box: self.generate_SED(widget, drawing_area, plot_box))
        self.plot_tab.pack_start(plot_button, False, False, 0)

        ###### TAB 4 : ENERGY DENSITIES #################

        self.plot_tab2 = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=5)
        plot_grid2 = Gtk.Grid()

        plot_box2 = Gtk.Box()
        plot_box2.set_size_request(800, 600)
        plot_box2.pack_start(plot_grid2, True, True, 0)

        self.plot_tab2.pack_start(plot_box2, True, True, 0)

        self.notebook.append_page(self.plot_tab2, Gtk.Label(label="Energie densities"))

        drawing_area2 = Gtk.DrawingArea()
        drawing_area2.set_size_request(800, 600)
        plot_grid2.attach(drawing_area2, 0, 0, 1, 1)

        plot_button2 = Gtk.Button.new_with_label("Plot")
        plot_button2.connect("clicked", lambda widget, drawing_area=drawing_area2, plot_box=plot_box2: self.generate_Edens(widget, drawing_area2, plot_box2))
        self.plot_tab2.pack_start(plot_button2, False, False, 0)

        ###### TAB 5 : TIMESCALES  #################

        self.plot_tab3 = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=5)
        plot_grid3 = Gtk.Grid()

        plot_box3 = Gtk.Box()
        plot_box3.set_size_request(800, 600)
        plot_box3.pack_start(plot_grid3, True, True, 0)

        self.plot_tab3.pack_start(plot_box3, True, True, 0)

        self.notebook.append_page(self.plot_tab3, Gtk.Label(label="Time scales"))

        drawing_area3 = Gtk.DrawingArea()
        drawing_area3.set_size_request(800, 600)
        plot_grid3.attach(drawing_area3, 0, 0, 1, 1)

        plot_button3 = Gtk.Button.new_with_label("Plot")
        plot_button3.connect("clicked", lambda widget, drawing_area=drawing_area3, plot_box=plot_box3: self.generate_timescale(widget, drawing_area3, plot_box3))
        self.plot_tab3.pack_start(plot_button3, False, False, 0)

        # Show the GUI
        self.maximize()
        self.show_all()
        
    def on_key_press(self, widget, event):
        return True  # Ignores the key press event
        
    def on_terminal_key_press_event(self, widget, event):
        # Handle Ctrl+C (copy) and Ctrl+V (paste)
        if event.state & Gdk.ModifierType.CONTROL_MASK and event.keyval == Gdk.KEY_c:
            self.terminal.copy_clipboard()
        elif event.state & Gdk.ModifierType.CONTROL_MASK and event.keyval == Gdk.KEY_v:
            self.terminal.paste_clipboard()

    def on_combo_changed(self, combo):
        self.selected_option = combo.get_active_text()

    def update_slider_values(self, widget=None):
        rblob      = self.rblob_scale.get_value()
        rdiss      = self.rdiss_scale.get_value()
        egammamin  = self.egammamin_scale.get_value()
        egammamax  = self.egammamax_scale.get_value()
        pgammamin  = self.pgammamin_scale.get_value()
        pgammamax  = self.pgammamax_scale.get_value()
        eindex     = self.eindex_scale.get_value()

        if rblob > rdiss:
            self.rblob_scale.set_value(2 * rdiss)

        if pgammamin > pgammamax:
            self.pgammamax_scale.set_value(pgammamin + 0.01)

        if egammamin > egammamax:
            self.egammamax_scale.set_value(egammamin + 0.01)

    def on_value_changed(self, widget, scale):
        rblob      = self.rblob_scale.get_value()
        rdiss      = self.rdiss_scale.get_value()
        egammamin  = self.egammamin_scale.get_value()
        egammamax  = self.egammamax_scale.get_value()
        pgammamin  = self.pgammamin_scale.get_value()
        pgammamax  = self.pgammamax_scale.get_value()
        eindex     = self.eindex_scale.get_value()

        if rblob > rdiss:
            self.rdiss_scale.set_value(rblob + 0.3)

        if pgammamin > pgammamax:
            self.pgammamax_scale.set_value(pgammamin + 0.01)

        if egammamin > egammamax:
            self.egammamax_scale.set_value(egammamin + 0.01)

        self.update_slider_values()

    def launch_shell_script(self, clicker):
        values = self.get_input_values()
        command = self.generate_shell_command(values)

        # Append a newline to execute the command in the terminal
        full_command = command + '\n'
        self.terminal.feed_child(full_command.encode())
        
    def cleanup(self, widget=None, event=None):
        for thread in self.running_threads:
            if thread.is_alive():
                thread.join()

        Gtk.main_quit()

    def on_terminal_exit(self, widget, exit_status):
        print("Terminal exited with status:", exit_status)

    def on_terminal_key_press(self, widget, event):
        if event.keyval == Gtk.KEY_c and event.state & Gtk.ModifierType.CONTROL_MASK:
            self.terminal.copy_clipboard()
        elif event.keyval == Gtk.KEY_v and event.state & Gtk.ModifierType.CONTROL_MASK:
            self.terminal.paste_clipboard()

    def on_terminal_button_press(self, widget, event):
        if event.button == Gtk.BUTTON_PRIMARY and event.state & Gtk.ModifierType.CONTROL_MASK:
            self.terminal.copy_clipboard()
        elif event.button == Gtk.BUTTON_SECONDARY and event.state & Gtk.ModifierType.CONTROL_MASK:
            self.terminal.paste_clipboard()

    def on_freeze_ext(self, checkbox):
        if checkbox.get_active():
            self.M_BH_scale.set_sensitive(False)
            self.L_disk_scale.set_sensitive(False)
            self.T_torus_scale.set_sensitive(False)
            self.BLR_radius_scale.set_sensitive(False)
            self.torus_radius_scale.set_sensitive(False)
            self.external_field = False
        else:
            self.M_BH_scale.set_sensitive(True)
            self.L_disk_scale.set_sensitive(True)
            self.T_torus_scale.set_sensitive(True)
            self.BLR_radius_scale.set_sensitive(True)
            self.torus_radius_scale.set_sensitive(True)
            self.external_field = True

    def on_freeze_proton(self, checkbox):
        if checkbox.get_active():
            self.pgammamin_scale.set_sensitive(False)
            self.pgammamax_scale.set_sensitive(False)
            self.pindex_scale.set_sensitive(False)
            self.plum_scale.set_sensitive(False)
            self.proton = False
        else:
            self.pgammamin_scale.set_sensitive(True)
            self.pgammamax_scale.set_sensitive(True)
            self.pindex_scale.set_sensitive(True)
            self.plum_scale.set_sensitive(True)
            self.proton = True

    def on_terminal_spawned(self, terminal, status, user_data):
        try:
            sh_file_directory = os.getcwd()

            terminal.spawn_async(
                Vte.PtyFlags.DEFAULT,
                sh_file_directory,
                ["/bin/bash"],
                [],
                GLib.SpawnFlags.DO_NOT_REAP_CHILD,
                None,
                None,
                -1,
                None
            )

        except Exception as e:
            print("Error: Failed to spawn terminal:", e)

    def on_combo_changed(self, combo):
        self.selected_option = combo.get_active_text()

    def get_input_values(self):
        self.rblob     = 10**float(self.rblob_scale.get_value())
        self.mag_field = 10**float(self.magfield_scale.get_value())
        self.egammamin = 10**float(self.egammamin_scale.get_value())
        self.egammamax = 10**float(self.egammamax_scale.get_value())
        self.pgammamin = 10**float(self.pgammamin_scale.get_value())
        self.pgammamax = 10**float(self.pgammamax_scale.get_value())
        self.eindex = float(self.eindex_scale.get_value())
        self.pindex = float(self.pindex_scale.get_value())
        self.elum = 10**float(self.elum_scale.get_value())
        self.plum = 10**float(self.plum_scale.get_value())
        self.M_BH = 10**float(self.M_BH_scale.get_value())
        self.L_disk = 10**float(self.L_disk_scale.get_value())
        self.T_torus = 10**float(self.T_torus_scale.get_value())
        self.BLR_radius = 10**float(self.BLR_radius_scale.get_value())
        self.torus_radius = 10**float(self.torus_radius_scale.get_value())
        self.lorentz = float(self.lorentz_scale.get_value())
        self.rdiss = 10**float(self.rdiss_scale.get_value())
        self.z = float(self.z_scale.get_value())

        if self.proton == False:
            self.plum = 1.

        if self.external_field == False:
            self.L_disk = 1.
            self.M_BH   = 1.
            self.rdiss  = 1.

        values = {
            "rblob":self.rblob,
            "magfield":self.mag_field,
            "egammamin":self.egammamin,
            "egammamax":self.egammamax,
            "pgammamin":self.pgammamin,
            "pgammamax":self.pgammamax,
            "eindex":self.eindex,
            "pindex":self.pindex,
            "elum":self.elum,
            "plum":self.plum,
            "black_hole_mass":self.M_BH,
            "disk_lum":self.L_disk,
            "torus_temperature":self.T_torus,
            "blr_radius":self.BLR_radius,
            "torus_radius":self.torus_radius,
            "lorentz":self.lorentz,
            "rdiss":self.rdiss,
            "redshift":self.z,
        }

        return values

    def generate_shell_command(self, values):
        command = f"docker cp ./AM3_ex_blazars.py am3_gui:/AM3/AM3_ex_blazars.py \n"
        command += f"docker exec -it am3_gui python3.10 /AM3/AM3_ex_blazars.py '{{\"rblob\":{values['rblob']},\"magfield\":{values['magfield']},\"egammamin\":{values['egammamin']},\"egammamax\":{values['egammamax']},\"pgammamin\":{values['pgammamin']},\"pgammamax\":{values['pgammamax']},\"eindex\":{values['eindex']},\"pindex\":{values['pindex']},\"elum\":{values['elum']},\"plum\":{values['plum']},\"black_hole_mass\":{values['black_hole_mass']},\"disk_lum\":{values['disk_lum']},\"torus_temperature\":{values['torus_temperature']},\"lorentz\":{values['lorentz']},\"rdiss\":{values['rdiss']},\"redshift\":{values['redshift']}}}' \n"

        return command

    def generate_SED(self, widget, drawing_area, plot_box):

        plt.rcParams.update({
            "text.usetex": True,
            "font.family": "serif",
            "font.size": 15,
        })

        path = os.getcwd()
        output_dir = os.path.join(path, "output/")

        # Create output directory if it doesn't exist
        if not os.path.exists(output_dir):
            os.makedirs(output_dir)

        copy = f"docker cp am3_gui:/AM3/output/. ./output/ \n"
        self.terminal.feed_child(copy.encode())
        time.sleep(2)

        eobs  = np.loadtxt(output_dir + 'eobs.txt')
        egrid_pho_obs = np.loadtxt(output_dir + 'egrid_pho_obs.txt')
        egrid_nu_obs = np.loadtxt(output_dir + 'egrid_nu_obs.txt')
        injected = np.loadtxt(output_dir + 'synchrotron.txt')
        bheitler = np.loadtxt(output_dir + 'bheitler.txt')
        annihil = np.loadtxt(output_dir + 'annihil.txt')
        pgamma = np.loadtxt(output_dir + 'pgamma.txt')
        proton_syn_ic = np.loadtxt(output_dir + 'proton_syn_ic.txt')
        pi0decay = np.loadtxt(output_dir + 'pi0decay.txt')
        all_nu = np.loadtxt(output_dir + 'all_nu.txt')

        disk = np.loadtxt(output_dir + 'disk.txt')
        torus = np.loadtxt(output_dir + 'torus.txt')

        # Create plot
        fig, ax = plt.subplots(1, figsize=(10, 10))

        mycolors = np.array([np.array([230,159,  0.]),
                             np.array([ 86,180,233.]),
                             np.array([  0,158,115.]),
                             np.array([240,228, 66.]),
                             np.array([  0,114,178.]),
                             np.array([213, 94,  0.]),
                             np.array([201,121,176.])])
        mycolors *= 1./255


        # Plot components
        ax.loglog(egrid_pho_obs, injected,
                    c=mycolors[0],
                    lw=1.7,
                    label=r'Accelerated e$^{-}$')
        ax.loglog(egrid_pho_obs, bheitler,
                    c=mycolors[1],
                    lw=1.7,
                    label=r'p$\gamma\rightarrow$pe$^+$e$^-$')
        ax.loglog(egrid_pho_obs, annihil,
                    c=mycolors[2],
                    lw=1.7,
                    label=r'$\gamma\gamma\rightarrow$e$^+$e$^-$')
        ax.loglog(egrid_pho_obs, pgamma,
                    c=mycolors[3],
                    lw=1.7,
                    label=r'p$\gamma\rightarrow\pi\rightarrow\mu\rightarrow$e')
        ax.loglog(egrid_pho_obs, proton_syn_ic,
                    c=mycolors[5],
                    lw=1.7,
                    label='proton syn+IC')
        ax.loglog(egrid_pho_obs, pi0decay,
                    c='gray',
                    ls=':',lw=1.7,
                    label=r'$\pi^0\rightarrow\gamma\gamma$')

        # Plot all-flavor neutrino spectrum
        ax.loglog(egrid_nu_obs, all_nu, label=r'$\nu$',
                   lw=1.7, color=sns.color_palette("colorblind",12)[6])

        # Plot thermal emission

        ax.loglog(eobs, disk, color='gray',lw=1.0,label='Disk+torus')
        ax.loglog(eobs, torus, color='gray',lw=1.0)

        ax.set_xlabel(r"$E$ [eV]")
        ax.set_ylabel(r"$\nu F_\nu$  / erg cm$^{-2}$ s$^{-1}$")
        #ax.set_axis([1e-6,1e18,1e-16,1e-9])
        ax.set_xlim(1e-6, 1e18)
        ax.set_ylim(1e-16, 1e-9)

        #ax.legend(loc=(-0.1,-0.55), fontsize=13,frameon=1,ncol=3)
        ax.legend()

        canvas = FigureCanvas(fig)

        # Set the size of the canvas to the size of the plot_box
        width = plot_box.get_allocated_width()
        height = plot_box.get_allocated_height()
        canvas.set_size_request(width, height)

        # Add the canvas to the plot box
        plot_box.remove(plot_box.get_children()[0])
        plot_box.pack_start(canvas, True, True, 0)
        plot_box.show_all()

        # Show the plot
        canvas.draw()

    def generate_Edens(self, widget, drawing_area, plot_box):

        plt.rcParams.update({
            "text.usetex": True,
            "font.family": "serif",
            "font.size": 15,
        })

        # Get individual SED components

        path = os.getcwd()
        output_dir = os.path.join(path, "output/")

        # Create output directory if it doesn't exist
        if not os.path.exists(output_dir):
            os.makedirs(output_dir)

        copy = f"docker cp am3_gui:/AM3/output/. ./output/ \n"
        self.terminal.feed_child(copy.encode())

        egrid_ele = np.loadtxt(output_dir + 'egrid_ele.txt')
        egrid_had = np.loadtxt(output_dir + 'egrid_had.txt')

        prim_e_cool = np.loadtxt(output_dir + 'prim_e_cool.txt')
        prim_e_no_cool = np.loadtxt(output_dir + 'prim_e_no_cool.txt')
        pairs_photpion = np.loadtxt(output_dir + 'pairs_photpion.txt')
        pairs_bethehei = np.loadtxt(output_dir + 'pairs_bethehei.txt')
        pairs_annihila = np.loadtxt(output_dir + 'pairs_annihila.txt')
        prim_p_cool = np.loadtxt(output_dir + 'prim_p_cool.txt')
        prim_p_no_cool = np.loadtxt(output_dir + 'prim_p_no_cool.txt')
        pions = np.loadtxt(output_dir + 'pions.txt')
        muons = np.loadtxt(output_dir + 'muons.txt')

        fig, ax = plt.subplots(1, figsize=(10, 10))

        ele_mass = (const.m_e * const.c ** 2).cgs.to(u.eV).value
        pro_mass = (const.m_p * const.c ** 2).cgs.to(u.eV).value

        colors = sns.color_palette("hsv", n_colors=10)
        color_ele_primary = colors[-1]
        color_ele_secondary = colors[-2]
        color_pro = colors[5]

        color_muon = colors[1]
        color_pion = colors[-7]

        mycolors = np.array([np.array([230,159,  0.]),
                     np.array([ 86,180,233.]),
                     np.array([  0,158,115.]),
                     np.array([240,228, 66.]),
                     np.array([  0,114,178.]),
                     np.array([213, 94,  0.]),
                     np.array([201,121,176.])])

        mycolors *= 1./255

        ax.loglog(egrid_ele,
                   prim_e_cool,
                   c=mycolors[0],
                   label='Primary e$^-$')

        ax.loglog(egrid_ele,
                   prim_e_no_cool,
                   c=mycolors[0], ls='--',
                   label='Primary e$^-$ (no cooling)')

        ax.loglog(egrid_ele,
                   pairs_photpion,
                   c=mycolors[3],
                   label=r'e$^\pm$ from $\pi$,$\mu$ decay')

        ax.loglog(egrid_ele,
                   pairs_bethehei,
                   c=mycolors[1],
                   label=r'e$^\pm$ from $\rm{p}\gamma\rightarrow \rm{p}\,\rm{e}^\pm$')

        ax.loglog(egrid_ele,
                   pairs_annihila,
                   c=mycolors[2],
                   label=r'e$^\pm$ from $\gamma\gamma\rightarrow \rm{e}^\pm$')

        ax.loglog(egrid_had,
                   prim_p_cool,
                   c=mycolors[5],
                   label='Primary protons')

        ax.loglog(egrid_had,
                   prim_p_no_cool,
                   c=mycolors[5],
                   ls='--',
                   lw=2,
                   label='Primary protons (no cooling)')

        ax.loglog(egrid_had,
                   pions,
                   c=color_pion, ls='-',
                   label=r'$\pi^\pm$')

        ax.loglog(egrid_had,
                   muons,
                   c=color_muon, ls='-',
                   label=r'$\mu^\pm$')

        ax.legend()
        ax.set_xlabel(r"$E^\prime$ [eV]")
        ax.set_ylabel(r"$E^{\prime2} dN/dE^\prime$ [GeV cm$^{-3}$]")

        ax.set_xlim(1e6, 1e17)
        ax.set_ylim(1e-13, 1e3)

        canvas = FigureCanvas(fig)

        # Set the size of the canvas to the size of the plot_box
        width = plot_box.get_allocated_width()
        height = plot_box.get_allocated_height()
        canvas.set_size_request(width, height)

        # Add the canvas to the plot box
        plot_box.remove(plot_box.get_children()[0])
        plot_box.pack_start(canvas, True, True, 0)
        plot_box.show_all()

        # Show the plot
        canvas.draw()

    def generate_timescale(self, widget, drawing_area, plot_box):

        plt.rcParams.update({
            "text.usetex": True,
            "font.family": "serif",
            "font.size": 15,
        })

        # Get individual SED components

        path = os.getcwd()
        output_dir = os.path.join(path, "output/")

        # Create output directory if it doesn't exist
        if not os.path.exists(output_dir):
            os.makedirs(output_dir)

        copy = f"docker cp am3_gui:/AM3/output/. ./output/ \n"
        self.terminal.feed_child(copy.encode())

        egrid_ele = np.loadtxt(output_dir + 'egrid_ele.txt')
        egrid_had = np.loadtxt(output_dir + 'egrid_had.txt')
        egrid_pho = np.loadtxt(output_dir + 'egrid_pho.txt')

        t_electron_syn = np.loadtxt(output_dir + 't_electron_syn.txt')
        t_electron_compton = np.loadtxt(output_dir + 't_electron_compton.txt')
        t_proton_bethe_heitler = np.loadtxt(output_dir + 't_proton_bethe_heitler.txt')
        t_photon_annihilation = np.loadtxt(output_dir + 't_photon_annihilation.txt')
        t_proton_photopion = np.loadtxt(output_dir + 't_proton_photopion.txt')
        escape_timescale = np.loadtxt(output_dir + 'escape_timescale.txt')

        fig, ax = plt.subplots(1, figsize=(10, 10))

        colors = sns.color_palette("hsv", n_colors=10)
        color_ele_primary = colors[-1]
        color_ele_secondary = colors[-2]
        color_pro = colors[5]

        color_muon = colors[-10]
        color_pion = colors[-7]

        mycolors = np.array([np.array([230,159,  0.]),
                     np.array([ 86,180,233.]),
                     np.array([  0,158,115.]),
                     np.array([240,228, 66.]),
                     np.array([  0,114,178.]),
                     np.array([213, 94,  0.]),
                     np.array([201,121,176.])])

        mycolors *= 1./255

        ax.loglog(egrid_ele,
                   t_electron_syn,
                   c=mycolors[0],
                   label='e synchrotron')
        ax.loglog(egrid_ele,
                   t_electron_compton,
                   c=mycolors[0], ls='--',
                   label='e inverse Compton')

        ax.loglog(egrid_had,
                   t_proton_bethe_heitler,
                   c=mycolors[1],
                   label=r'$\rm{p}\gamma\rightarrow \rm{p}\,\rm{e}^\pm$')

        ax.loglog(egrid_pho,
                   t_photon_annihilation,
                   c=mycolors[2],
                   label=r'$\gamma\gamma\rightarrow \rm{e}^\pm$')

        ax.loglog(egrid_had,
                   t_proton_photopion,
                   c=mycolors[3],
                   label=r'$\rm{p}\gamma\rightarrow \rm{p}\pi\cdots$')

        ax.loglog([egrid_ele[0], egrid_had[-1]],
                   escape_timescale,
                   c='k',
                   lw=0.5,
                   label=r'Escape ($R_\mathrm{b}^\prime/c$)')

        ax.legend()
        ax.set_xlabel(r"$E^\prime$ [eV]")
        ax.set_ylabel(r"$t^\prime$ [s]")
        ax.set_xlim(1e7, 1e20)
        ax.set_ylim(1e1, 1e12)

        canvas = FigureCanvas(fig)

        # Set the size of the canvas to the size of the plot_box
        width = plot_box.get_allocated_width()
        height = plot_box.get_allocated_height()
        canvas.set_size_request(width, height)

        # Add the canvas to the plot box
        plot_box.remove(plot_box.get_children()[0])
        plot_box.pack_start(canvas, True, True, 0)
        plot_box.show_all()

        # Show the plot
        canvas.draw()

if __name__ == "__main__":
    win = GUI()
    Gtk.main()
