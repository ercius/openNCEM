""" Python script for acquiring STEM tomography tilt series
manually. This script saves all metdata and images
in an EMD Berkeley file. It allows the user to take
multiple images per tilt angle or a STEM scan
rotation series for dose fractionation and drift
correction. It works with both the TEAM Stage
and the FEI Compustage which can be selected
using input arguments when the script is initially run.

author: Peter Ercius, percius@lbl.gov, Wolfgang Theis, Birmingham UK
"""

__version__ = 8.0  # version number for this program
__author__ = 'Peter Ercius, percius@lbl.gov'

from pathlib import Path
import uuid
import os
import time
import argparse

import numpy as np

import h5py
import tkinter as tk
from tkinter import ttk, messagebox
from PIL import Image, ImageTk

# For connections to microscope and TIA
from comtypes.client import CreateObject
from comtypes.safearray import safearray_as_ndarray  # get data across COM barrier fast

class STEM_tomo:
    def __init__(self, root):

        self.get_position = self.get_position_compustage  # use compustage goto function
        self.tilt_stage = self.compustage_goto_alpha # use compustage tilting function
        self.microscope_name = 'TFS FEI'
        self.stage_type = 'compustage'
        self.default_directory = 'G:/UserData'
        self.max_bin = 0

        self.TIA = None
        self._microscope = None
        self.Stage = None
        self.Acq = None
        self.Proj = None
        self.Ill = None
        self.detector0 = None

        # For review tab
        self.showindex = 0
        self.showsubindex = 0
        self.showset = 0
        self.curtiltnr = 0

        self.root = root
        self.root.title("STEM Tomo v{}".format(__version__))
        self.root.geometry("1000x700")
        
        # Create main container frame
        main_frame = tk.Frame(root)
        main_frame.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)

        # Add a status bar at the bottom
        # Create status bar frame
        self.status_frame = tk.Frame(main_frame, relief=tk.SUNKEN, bd=1)
        self.status_frame.pack(side=tk.BOTTOM, fill=tk.X)
        
        # Create status label
        self.status_label = tk.Label(self.status_frame, text="Ready", anchor=tk.W)
        self.status_label.pack(side=tk.LEFT, padx=5, pady=2)
        self.update_status('Idle...')
        
        # Left side - Image
        self.image_frame = tk.Frame(main_frame, width=600, height=600, bg='gray90')
        self.image_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=10, pady=10)
        self.image_frame.pack_propagate(False)
        
        # Initialize image label
        self.image_label = None
        self.load_image()
        
        # Right side - Tabs
        tab_frame = tk.Frame(main_frame, width=300)
        tab_frame.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)
        
        # Create notebook for tabs
        self.notebook = ttk.Notebook(tab_frame)
        self.notebook.pack(fill=tk.BOTH, expand=True)
        
        # Create tabs
        self.search_tab = ttk.Frame(self.notebook)
        self.acquire_tab = ttk.Frame(self.notebook)
        self.review_tab = ttk.Frame(self.notebook)

        # Add tabs to notebook
        self.notebook.add(self.search_tab, text="Search")
        self.notebook.add(self.acquire_tab, text="Acquire")
        self.notebook.add(self.review_tab, text="Review")

        # Configure tabs
        self.setup_search_tab()
        self.setup_acquire_tab()
        self.setup_review_tab()
        
        # Connect to the microscope scripting and TIA
        self.on_connect()

    def setup_search_tab(self):
        """Configure the Search tab"""
        # Create container frame with padding
        self.search_tab.grid_columnconfigure(0, weight=1)
        container = tk.Frame(self.search_tab)
        #container.pack(padx=20, pady=20, anchor='nw')
        container.grid(sticky='nsew', padx=20, pady=20)
        container.grid_columnconfigure(1, weight=1)
        
        position_frame = tk.LabelFrame(container, text="Stage position", padx=5, pady=5, font=('Arial', 10, 'bold'))
        position_frame.grid(row=0, sticky='ew', padx=0, pady=10) 
        self.label_position = tk.Label(position_frame, text="stage position:")
        self.label_position.grid(row=1, sticky='ew', padx=0, pady=5)
        self.label_angle = tk.Label(position_frame, text="stage angles:")
        self.label_angle.grid(row=2, sticky='ew', padx=0, pady=5)
        self._btn_get_position = tk.Button(position_frame, text="Get Position",
                                          command=self.update_search_position,
                                          padx=5, pady=2)
        self._btn_get_position.grid(row=3, sticky='ew', padx=0, pady=5)
        position_frame.grid_columnconfigure(2, weight=1)
        
        self._btn_search_image = tk.Button(container, text="Search image",
                                          command=self.on_search_image,
                                          padx=5, pady=2)
        self._btn_search_image.grid(row=4, sticky='nsew', padx=0, pady=5)
        
    def setup_acquire_tab(self):
        """Configure the Acquire tab"""
        # Create container frame with padding
        container = tk.Frame(self.acquire_tab)
        container.pack(padx=20, pady=20, anchor='nw')

        # File Parameters section
        file_frame = tk.LabelFrame(container, text="File Parameters", padx=5, pady=5, font=('Arial', 10, 'bold'))
        file_frame.grid(row=0, column=0, sticky='ew', padx=0, pady=10)        
        label_file_prefix = tk.Label(file_frame, text='File name')
        label_file_prefix.grid(row=1, column=0, sticky='w', padx=5, pady=0)
        self.file_name_prefix = tk.Entry(file_frame, width=30)
        self.file_name_prefix.insert(0, 'TiltSeries1')
        self.file_name_prefix.grid(row=2, column=0, sticky='ew', padx=5, pady=0)
        
        self._btn_new_file = tk.Button(file_frame, text='Change file name',
                                       command=self.on_new_file_name,
                                       padx=0, pady=10)
        self._btn_new_file.grid(row=3, column=0, sticky='w', padx=5, pady=0)
        
        label_directory = tk.Label(file_frame, text='Output directory')
        label_directory.grid(row=4, column=0, sticky='w', padx=5, pady=0)
        default_dir = Path(self.default_directory)
        # Fill box with a directory that exists
        if default_dir.exists():
            dir_value = default_dir
        else:
            dir_value = os.getcwd()
        self.directory_entry = tk.Entry(file_frame, width=30)
        self.directory_entry.insert(0, dir_value)
        self.directory_entry.grid(row=5, column=0, sticky='ew', padx=5, pady=0)
        
        # Acquire parameters section
        acquire_frame = tk.LabelFrame(container, text="Acquisition parameters", padx=5, pady=5, font=('Arial', 10, 'bold'))
        acquire_frame.grid(row=6, column=0, sticky='ew', padx=0, pady=10)        
        dwell_label = tk.Label(acquire_frame, text='Dwell time (usec)')
        dwell_label.grid(row=7, column=0, sticky='w', padx=5, pady=0)
        self.dwell_entry = tk.Entry(acquire_frame, width=30)
        self.dwell_entry.insert(0, '12')
        self.dwell_entry.grid(row=8, column=0, sticky='ew', padx=5, pady=0)
        
        binning_label = tk.Label(acquire_frame, text='Binning')
        binning_label.grid(row=9, column=0, sticky='w', padx=5, pady=0)
        self.binning_entry = tk.Entry(acquire_frame, width=30)
        self.binning_entry.insert(0, '4')
        self.binning_entry.grid(row=10, column=0, sticky='ew', padx=5, pady=0)
        
        repeat_label = tk.Label(acquire_frame, text='Number of images per aquire')
        repeat_label.grid(row=11, column=0, sticky='w', padx=5, pady=0)
        self.repeat_entry = tk.Entry(acquire_frame, width=30)
        self.repeat_entry.insert(0, '1')
        self.repeat_entry.grid(row=12, column=0, sticky='ew', padx=5, pady=0)
        
        rotation_label = tk.Label(acquire_frame, text='Number of scan rotations (2 or 4 override repeats)')
        rotation_label.grid(row=13, column=0, sticky='w', padx=5, pady=0)
        
        # Rotation Series radio buttons
        rotation_frame = tk.LabelFrame(acquire_frame, text="Rotation Series", padx=5, pady=0)
        rotation_frame.grid(row=14, column=0, columnspan=2, sticky='w', padx=5, pady=0)
        
        self.rotation_var = tk.StringVar(value='0')  # Default selection is no rotations
        
        self.rb0 = tk.Radiobutton(rotation_frame, text="0", variable=self.rotation_var, value='0')
        self.rb0.pack(side='left', padx=5)
        self.rb1 = tk.Radiobutton(rotation_frame, text="2", variable=self.rotation_var, value='2')
        self.rb1.pack(side='left', padx=5)
        self.rb2 = tk.Radiobutton(rotation_frame, text="4", variable=self.rotation_var, value='4')
        self.rb2.pack(side='left', padx=5)
        
        self._btn_acquire = tk.Button(acquire_frame, text='Acquire',
                                      command=self.on_acquire,
                                      padx=5, pady=2)
        self._btn_acquire.grid(row=15, column=0, sticky='w', padx=5, pady=0)
        
        # Set angle section
        angles_frame = tk.LabelFrame(container, text="Set stage angles", padx=5, pady=5, font=('Arial', 10, 'bold'))
        angles_frame.grid(row=16, column=0, sticky='ew', padx=0, pady=10)
        alpha_label = tk.Label(angles_frame, text='Alpha (degrees)')
        alpha_label.grid(row=17, column=0, columnspan=2, sticky='w', padx=5, pady=0)
        self.alpha_entry = tk.Entry(angles_frame, width=30)
        self.alpha_entry.insert(0, '0')
        self.alpha_entry.grid(row=18, column=0, sticky='ew', padx=5, pady=0)
        self.confirm_goto = tk.BooleanVar(value=True)
        self.goto_checkbox = tk.Checkbutton(angles_frame, text='Confirm go to', 
                                           variable=self.confirm_goto)
        self.goto_checkbox.grid(row=19, column=0, sticky='w', padx=5, pady=0)
        self._btn_goto = tk.Button(angles_frame, text='Tilt to alpha angle',
                                   command=self.on_goto_alpha,
                                   padx=5, pady=2)
        self._btn_goto.grid(row=20, column=0, sticky='w', padx=5, pady=0)
    
    def setup_review_tab(self):
        """Configure the Review tab"""
        container = tk.Frame(self.review_tab)
        container.pack(padx=20, pady=20, anchor='nw')
        
        # Display position labels
        self.review_position_label = tk.Label(container, text='Position')
        self.review_position_label.grid(row=0, column=0, sticky='w', padx=0, pady=5)
        
        self.review_alpha_label = tk.Label(container, text='Alpha angle')
        self.review_alpha_label.grid(row=1, column=0, sticky='w', padx=0, pady=0)
        
        self.review_index_label = tk.Label(container, text='Image index')
        self.review_index_label.grid(row=3, column=0, sticky='w', padx=0, pady=0)
        
        # Goto button
        self._btn_review_goto = tk.Button(container, text='Goto displayed position and angle',
                                          command=self.on_goto_displayed,
                                          padx=5, pady=2)
        self._btn_review_goto.grid(row=4, column=0, sticky='e', padx=0, pady=2)
        
        # Image navigation buttons frame
        button_frame = tk.Frame(container)
        button_frame.grid(row=5, column=0, columnspan=2, sticky='ew', padx=0, pady=0)
        
        self._btn_previous = tk.Button(button_frame, text='Show previous',
                                       command=self.on_previous,
                                       padx=5, pady=2)
        self._btn_previous.pack(side='left', padx=0, pady=5)
        
        self._btn_next = tk.Button(button_frame, text='Show next',
                                   command=self.on_next,
                                   padx=5, pady=2)
        self._btn_next.pack(side='left', padx=10)

    # Connect to the microscope and setup STEM detectors
    def on_connect(self):
        """ Connects to the microscope, TIA scanning software
        
        """
        try:
            self._microscope = CreateObject('TEMScripting.Instrument')
            print("Connected to microscope")
        except:
            print("Microscope connection failed")
            raise
        try:
            self.TIA = CreateObject('ESVision.Application')
            print('Connected to TIA')
        except:
            print('Connection to TIA failed')
            raise

        try:
            # Get microscope interfaces
            self.Acq = self._microscope.Acquisition
            self.Proj = self._microscope.Projection
            self.Ill = self._microscope.Illumination
            self.Stage = self._microscope.Stage  # FEI stage. Not needed for TEAM Stage

            self.detector0 = self.Acq.Detectors(0)  # older pythoncom versions might require square brackets []
        except:
            print('Connections to microscope interfaces failed.')
            raise

        self._microscope.Acquisition.AddAcqDevice(self.detector0)
        
        # Determine the image size with the maximum binning value
        self.determine_max_binning()
    
    def update_status(self, message):
        """Update the status bar text"""
        self.status_label.config(text=message)
        self.root.update_idletasks()  # Force immediate update
    
    def initialize_emd_file(self):
        """ Initialize the file and tags for HDF5 / EMD file format

        """
        print('init emd file: {}'.format(self.full_file_name))

        with h5py.File(self.full_file_name, 'w') as f:
            # EMD file version major and minor
            f['/'].attrs['version_major'] = 0
            f['/'].attrs['version_minor'] = 1
            
            # Version of this program
            f['/'].attrs['stemtomo version'] = __version__
            
            dataroot = f.create_group('data')
            dataroot.attrs['filename'] = str(self.Fprefix)
            dataroot.attrs['stemtomo version'] = __version__

            dataTop = dataroot.create_group('raw')
            dataTop.attrs['nextindex'] = 0
            dataTop.attrs['nextset'] = 0
            dataTop.attrs['emd_group_type'] = 1
            dataTop.attrs['uuid'] = str(uuid.uuid1())
            
            dataTop.attrs['rot_setting'] = self.rot_setting
            if self.rot_setting == 1:
                dataTop.attrs['rotations'] = [0, 90]
                self.repeats = 2
            elif self.rot_setting == 2:
                dataTop.attrs['rotations'] = [0, 90, 45, 135]
                self.repeats = 4
            else:
                dataTop.attrs['rotations'] = 'none'

            dataTop.attrs['images per set'] = self.repeats
            dataTop.attrs['binning'] = self.binning
            dataTop.attrs['max binning'] = self.max_binning
            dataTop.attrs['dwell time'] = self.dwell

            pix = self.max_binning / self.binning
            # Create dataset with shape [alpha, repeats, Y, X]
            _ = dataTop.create_dataset('data', (1, self.repeats, pix, pix,), '<u2', maxshape=(None, self.repeats, pix, pix),
                                       chunks=(1, 1, pix, pix))

            # Create the EMD dimension datasets
            dim4 = dataTop.create_dataset('dim4', (1,), 'f', maxshape=(pix,))
            dim4.attrs['name'] = np.string_('X')
            dim4.attrs['units'] = np.string_('n_m')
            dim3 = dataTop.create_dataset('dim3', (1,), 'f', maxshape=(pix,))
            dim3.attrs['name'] = np.string_('Y')
            dim3.attrs['units'] = np.string_('n_m')
            dim1 = dataTop.create_dataset('dim1', (1,), 'f', maxshape=(None,))
            dim1.attrs['name'] = np.string_('Alpha')
            dim1.attrs['units'] = np.string_('degrees')

            dim2 = dataTop.create_dataset('dim2', (1,), 'f', maxshape=(self.repeats,))
            if int(self.rot_setting) == 1 | int(self.rot_setting == 2):
                dim2.attrs['name'] = np.string_('Scan rotation')  # Need to make this STEM rotation angle if applicable
                dim2.attrs['units'] = np.string_('degrees')
            else:
                dim2.attrs['name'] = np.string_('image in set')  # Need to make this STEM rotation angle if applicable
                dim2.attrs['units'] = np.string_('num')

            # Create other datasets to hold other metadata during acquisition
            tiltangles = dataTop.create_dataset('tiltangles', (1,), 'f', maxshape=(None,))
            tiltangles.attrs['values'] = ['tilt angle']
            tiltangles.attrs['index'] = ['alpha tilt (dim1)']

            imagesetparameters = dataTop.create_dataset('imageSetParameters', (6, 1), 'f', maxshape=(6, None))
            imagesetparameters.attrs['values'] = ['x', 'y', 'z', 'alpha', 'beta', 'timestamp']
            imagesetparameters.attrs['index'] = ['tilt number (dim1)']

            imageparameters = dataTop.create_dataset('imageParameters', (6, 1), 'f', maxshape=(6, None))
            imageparameters.attrs['values'] = ['image set', 'rep number', 'scanRotation', 'pixelSizeX', 'pixelSizeY',
                                               'timestamp']
            imageparameters.attrs['index'] = ['image number']

            microscope = f.create_group('microscope')
            microscope.attrs['name'] = self.microscope_name
            microscope.attrs['high tension'] = self._microscope.Gun.HTValue
            microscope.attrs['spot size'] = self.Ill.SpotsizeIndex
            microscope.attrs['magnification'] = self.Ill.StemMagnification
            microscope.attrs['convergence angle'] = self.Ill.ConvergenceAngle
            microscope.attrs['camera length'] = self.Proj.CameraLength
            microscope.attrs['stage type'] = self.stage_type
            
            stage = f.create_group('user')

    def set_stem_acq_vals(self):
        self.myStemAcqParams = self.Acq.Detectors.AcqParams
        self.myStemAcqParams.Binning = self.binning
        self.myStemAcqParams.ImageSize = 0  # self._microscope.ACQIMAGESIZE_FULL
        self.myStemAcqParams.DwellTime = self.dwell
        self.Acq.Detectors.AcqParams = self.myStemAcqParams

    def set_stem_search_vals(self):
        self.myStemSearchParams = self.Acq.Detectors.AcqParams
        self.myStemSearchParams.Binning = 8
        self.myStemSearchParams.ImageSize = 0  # self._microscope.ACQIMAGESIZE_FULL
        self.myStemSearchParams.DwellTime = 2e-6
        self.Acq.Detectors.AcqParams = self.myStemSearchParams

    def get_acq_vals(self):
        """ Retrieves the acquisition values from the acquire tab
        
        """
        self.Fprefix = self.file_name_prefix.get()
        self.Fdir = self.directory_entry.get()
        self.full_file_name = (Path(self.Fdir) / Path(self.Fprefix)).with_suffix('.emd')
        self.dwell = float(self.dwell_entry.get()) * 1e-6  # Change to microseconds
        self.binning = int(self.binning_entry.get())
        self.repeats = int(self.repeat_entry.get())
        self.rot_setting = self.rotation_var.get()

    def get_position_compustage(self):
        """ Get compustage position

        Returns
        -------
        : tuple
        The (X, Y, Z, alpha, beta) position and tilt angles.

        """
        stageObj = self.Stage.Position
        posArray = (stageObj.X, stageObj.Y, stageObj.Z,
                    stageObj.A, stageObj.B)
        return posArray

    def getPixelSize(self):
        """ Get the pixel calibration from TIA. This is in meters.
        
        Note: Getting the images calX and calY does not always work. Its better to
        get the scanning server scan resolution.
        """
        self.calX = self.TIA.ScanningServer().ScanResolution # in meters
        self.calY = self.TIA.ScanningServer().ScanResolution
    
    def on_goto_alpha(self):
        """ Go to the angles that the user requested while keeping the x,y,z
        consistent.
        """
        alpha = float(self.alpha_entry.get())
        print(self.confirm_goto.get())
        if self.confirm_goto.get():
            cur_p = self.get_position() # get the current position in meters and radians
            p = (cur_p[0]*1e6, cur_p[1]*1e6, cur_p[2]*1e6, alpha, 0) # create a tuple with the new alpha
            answer = False # default is to cancel
            answer = messagebox.askyesno(
                'Confirm new position',
                'X = {0[0]:0.2}\nY = {0[1]:0.2f}\nZ = {0[2]:0.2f}\nAlpha = {0[3]:0.2f}\nBeta = {0[4]:0.2f}'.format(p),
                icon='warning'
            )
        else:
            answer = True
        
        if answer:
            print('Tilting to {:0.2f}'.format(alpha))
            self.tilt_stage(alpha)
        else:
            print('Cancelling tilt operation.')
    
    def compustage_goto_alpha(self, alpha):
        """ Set the compustage alpha angle to the new value.
        The input is a tuple of which only the 4th element
        (the alpha value) will be used.
        
        """
        cur_position = self.Stage.position # get a position 
        cur_position.A = alpha * np.pi / 180. # convert to radians
        self.Stage.goto(cur_position, 8) # change only the stage alpha angle
    
    def update_search_position(self):
        """Update the poxition text on the search tab"""
        pos = self.get_position()
        xyz_formatted = '{:0.2}, {:0.2}, {:0.2} um'.format(pos[0]*1e6,pos[1]*1e6,pos[2]*1e6)
        ab_formatted = '{:0.2}, {:0.2} degrees'.format(pos[3]*180/np.pi, pos[4]*180/np.pi)
        self.label_position.config(text=xyz_formatted)
        self.label_angle.config(text=ab_formatted)
            
    def on_search_image(self):
        """ Acquire an quick image for the search page

        """

        # Stop an ongoing acquisition
        self.stopAcqusition()

        # Acquire a quick image
        self.set_stem_search_vals()
        acquiredImageSet = self.Acq.AcquireImages()

        with safearray_as_ndarray:
            image_data = acquiredImageSet(0).AsSafeArray  # get data as ndarray

        self.display_array(image_data)
        self.update_search_position()
        
        self.update_status('Search image acquired (not saved)')
    
    def load_image(self):
        """Load and display an image, or create a placeholder"""
        # Clear existing content
        for widget in self.image_frame.winfo_children():
            widget.destroy()
            
        try:
            # Try to load an image file (replace 'sample.jpg' with your image path)
            image = Image.open("sample.jpg")
            image = image.resize((380, 460), Image.Resampling.LANCZOS)
            photo = ImageTk.PhotoImage(image)
            
            self.image_label = tk.Label(self.image_frame, image=photo)
            self.image_label.image = photo  # Keep a reference
            self.image_label.pack(expand=True)
        except:
            # If no image file, create a placeholder
            self.image_label = tk.Label(self.image_frame, text="Image Placeholder\n\n[Your Image Here]", 
                                       bg='gray80', fg='gray40', font=('Arial', 14))
            self.image_label.pack(expand=True, fill=tk.BOTH)
    
    def display_array(self, array):
        """Display a numpy array as an image"""
        # Clear existing content
        for widget in self.image_frame.winfo_children():
            widget.destroy()
        
        # Normalize array to 0-255 range for display
        normalized = ((array - array.min()) / (array.max() - array.min()) * 255).astype(np.uint8)
        
        # Create PIL Image from array
        image = Image.fromarray(normalized, mode='L')  # 'L' for grayscale
        
        # Convert to PhotoImage
        photo = ImageTk.PhotoImage(image)
        
        # Display the image
        self.image_label = tk.Label(self.image_frame, image=photo)
        self.image_label.image = photo  # Keep a reference
        self.image_label.pack(expand=True)
        
        # Add info label
        info_label = tk.Label(self.image_frame, 
                              text="STEM image\nMin: {:.3f}, Max: {:.3f}".format(array.min(), array.max()),
                              bg='gray90', fg='black')
        info_label.pack(pady=5)
    
    def determine_max_binning(self):
        """Determines the size of an image with binning set to 1.
        On some TFS microscopes this is 2048 and others it is 4096."""
        print('Determine maximum STEM binning')
        
        # Stop any ongoing acquisition and blank
        self.stopAcqusition()
        self.Ill.BeamBlanked = True
        
        # Acquire an image
        self.set_stem_search_vals()
        acquiredImageSet = self.Acq.AcquireImages()

        with safearray_as_ndarray:
                image_data = acquiredImageSet(0).AsSafeArray # get data as ndarray

        # Maximum binning is the shape divided by the current binning
        self.max_binning = image_data.shape[0] * self.myStemSearchParams.Binning

    def on_previous(self):
        self.showindex = self.showindex - 1
        self.show_image_from_file()

    def on_next(self):
        self.showindex = self.showindex + 1
        self.show_image_from_file()

    def on_goto_displayed(self):
        self.stage_goto(self.DispPosangles)

    def on_new_file_name(self):
        self.new_file_name()

    def set_acquire_editable(self, state):
        if state:
            set_state = 'normal'
        else:
            set_state = 'disabled'
            
        #self._btn_acquire['state'] = set_state
        #self.file_name_prefix['state'] = set_state
        #self.directory_entry['state'] = set_state
        self.dwell_entry['state'] = set_state
        self.binning_entry['state'] = set_state
        self.repeat_entry['state'] = set_state
        self.rb0['state'] = set_state
        self.rb1['state'] = set_state
        self.rb2['state'] = set_state
        
    def toggle_entry_editable(self):
        if self.label_set_a_name['state'] == 'normal':
            self.label_set_a_name.config(state='readonly')
        else:
            self.label_set_a_name.config(state='normal')
        
    def new_file_name(self):
        self.Fprefix = self.file_name_prefix.get()
        self.Fdir = self.directory_entry.get()
        self.full_file_name = (Path(self.Fdir) / Path(self.Fprefix)).with_suffix('.emd')
        if self.full_file_name.exists():
            self.set_acquire_editable(True)
            # copy all parameters from file
            with h5py.File(self.full_file_name, 'r') as f:
                dataroot = f['data']
                dataTop = dataroot['raw']
                self.repeats = int(dataTop.attrs.get('images per set'))
                self.rot_setting = dataTop.attrs['rot_setting']
                self.binning = int(dataTop.attrs.get('binning'))
                self.max_binning = int(dataTop.attrs.get('max binning'))
                self.dwell = dataTop.attrs['dwell time'] # usec
                self.repeat_entry.delete(0, tk.END)
                self.repeat_entry.insert(0, str(self.repeats))
                self.rotation_var.set(self.rot_setting)
                self.binning_entry.delete(0, tk.END)
                self.binning_entry.insert(0, str(self.binning))
                self.dwell_entry.delete(0, tk.END)
                dwell_text = '{:0.3}'.format(self.dwell * 1e6)
                self.dwell_entry.insert(0, dwell_text)
                self.set_acquire_editable(False)
        else:
            self.set_acquire_editable(True)

    def show_image_from_file(self):
        """Show a specific image from the current data set"""
        with h5py.File(self.full_file_name, 'a') as f:  # open and expand if file exists
            dataroot = f['data']
            dataTop = dataroot['raw']
            dset = dataTop['data']
            nindex = dataTop.attrs.get('nextindex')

            # check that index is in range
            if (self.showindex < dataTop.attrs.get('nextindex', 0)) and (self.showindex >= 0):
                self.showset = dataTop['imageParameters'][0, self.showindex]
                self.showsubindex = dataTop['imageParameters'][1, self.showindex]
                image_data = dset[self.showset, self.showsubindex, :, :]
                self.calX = dataTop['dim4'][1] - dataTop['dim4'][0]
                self.calY = dataTop['dim3'][1] - dataTop['dim3'][0]
                self.display_array(image_data)
                
                self._lDispIndex.SetLabel('Image shown: ' + str(self.showindex))
                Position = dataTop['imageSetParameters'][0:5, self.showset]
                self._lDispFinePos.SetLabel('Fine position not recorded')
                self._lDispPos.SetLabel('(X, Y , Z) = ({0[0]}, {0[1]}, {0[2]})'.format(Position))
                self._lDispAlphaGamma.SetLabel('Alpha = {0[3]}, Gamma or Beta = {0[4]}'.format(Position))
                self.DispPosangles = Position[:]

    def stopAcqusition(self):
        if self.TIA.AcquisitionManager().isAcquiring:
            self.TIA.AcquisitionManager().Stop()
        
    def on_acquire(self):
        """ Acquire the image(s) for the tilt series stack. Save
        them to the EMD file after all acquisitions are complete
        to speed up the acquisition.

        """
        # Stop an ongoing acquisition
        self.stopAcqusition()

        # Save the data and acquisition information to HDF5/EMD
        # Expand the HDF5 dataset if exists. Otherwise create a new file
        newfile = 0
        self.get_acq_vals()
        if not self.full_file_name.exists():
            self.initialize_emd_file()
            self.set_acquire_editable(False)
            newfile = 1
        else:
            self.new_file_name()

        self.set_stem_acq_vals()

        acquisition_times = []

        # Create a STEM rotation array
        rot0 = self.Ill.StemRotation
        rotNum = self.rot_setting
        if rotNum == 1:  # 2 rotations is selected
            rotArray = np.array((rot0, rot0 + np.pi / 2.0))  # 0, 90 pair
            self.repeats = 2
        elif rotNum == 2:  # 4 rotations is selected
            rotArray = np.array((rot0, rot0 + np.pi / 2.0, rot0 + np.pi / 4.0,
                                 rot0 + 3.0 * np.pi / 4.0))  # 0, 90 , 45, 135 degrees in that order
            self.repeats = 4
        else:
            rotArray = rot0 * np.ones(self.repeats)
        
        self.repeat_entry.delete(0, tk.END)
        self.repeat_entry.insert(0, str(self.repeats))

        # Acquire the images
        temp_data = np.zeros((self.repeats, int(self.max_binning / self.binning), int(self.max_binning / self.binning)))
        for x in range(0, self.repeats):
            self.update_status('Acquiring image {}...'.format(x + 1))

            self.Ill.StemRotation = rotArray[x]

            # Acquire an image
            self.Ill.BeamBlanked = False
            acquisition_times.append(time.time())
            acquiredImageSet = self.Acq.AcquireImages()
            self.Ill.BeamBlanked = True

            with safearray_as_ndarray:
                self.image_data = acquiredImageSet(0).AsSafeArray  # get data as ndarray
            temp_data[x, :, :] = self.image_data  # store data to write to disk later

            # Show the image in the main window
            self.display_array(self.image_data)
            
            #self.review_index_label.set('Image shown: from current aquired set #{}'.format(x))
            self.update_status('Finished Acquisition image {}...'.format(x + 1))
        
        # Update the pixel size
        self.getPixelSize()
        
        # Set STEM rotation back to the original value
        self.Ill.StemRotation = rot0

        # Save the data to the currently open file name
        with h5py.File(self.full_file_name, 'a') as f:
            dataroot = f['data']
            dataTop = dataroot['raw']
            dset = dataTop['data']

            if newfile == 1:
                # Set up the calibrated dimension arrays for a new file
                f['microscope'].attrs['pixel size'] = (self.calY, self.calX)
                image_shape = self.image_data.shape
                xdim = np.linspace(0, (image_shape[0] - 1) * self.calX * 1e9,
                                   image_shape[0])  # multiply by 1e9 for nanometers
                ydim = np.linspace(0, (image_shape[1] - 1) * self.calY * 1e9, image_shape[1])

                dataTop['dim4'].resize(image_shape[0], 0)
                dataTop['dim3'].resize(image_shape[1], 0)
                dataTop['dim4'][:] = xdim
                dataTop['dim3'][:] = ydim

                dataTop['dim2'].resize(self.repeats, 0)
                if (self.rot_setting == 1) | (
                        self.rot_setting == 2):  # use rotation series angles if taking a rotation series
                    dataTop['dim2'][:] = rotArray * 180.0 / np.pi
                    dataTop['dim2'].attrs['name'] = np.string_('scan rotation')
                    dataTop['dim2'].attrs['units'] = np.string_('degrees')
                else:
                    dataTop['dim2'][:] = range(0, self.repeats)

            # Data common to set
            pos = self.get_position()
            nset = dataTop.attrs.get('nextset')
            dataTop.attrs['nextset'] = nset + 1
            dataTop['dim1'].resize(nset + 1, 0)
            dataTop['dim1'][nset] = pos[3]  # Use Alpha tilt angle in dim1
            dataTop['tiltangles'].resize((nset + 1,))
            dataTop['tiltangles'][-1] = pos[3]  # Save the current tilt angle in an easily readable array
            dataTop['imageSetParameters'].resize(nset + 1, 1)  # resize the second dimension
            dataTop['imageSetParameters'][0:5, nset] = pos  # save the current position
            dataTop['imageSetParameters'][5, nset] = acquisition_times[0]  # save the acquisition time

            # Write the data to disk
            for x in range(0, self.repeats):
                self.update_status('Writing image(s) ' + str(x + 1) + ' ...')

                self.image_data = np.squeeze(temp_data[x, :, :])  # write temporary data to disk

                nindex = dataTop.attrs.get('nextindex')
                dataTop.attrs['nextindex'] = nindex + 1
                dset.resize(nset + 1, 0)  # increase the alpha axis data shape
                dset[nset, x, :, :] = self.image_data

                dataTop['imageParameters'].resize(nindex + 1, 1)  # resize the second dimension
                dataTop['imageParameters'][0, nindex] = nset
                dataTop['imageParameters'][1, nindex] = x
                dataTop['imageParameters'][2, nindex] = rotArray[x]
                dataTop['imageParameters'][3, nindex] = self.calX
                dataTop['imageParameters'][4, nindex] = self.calY
                dataTop['imageParameters'][5, nindex] = acquisition_times[x]

            f['microscope'].attrs['STEM rotations'] = rotArray

        self.update_status('Idle...')
        #self.review_index_label.delete(0, tk.END)
        #self.review_index_label.set('Image shown: ' + str(nindex))
        self.showindex = nindex

def main():
    # Parse the arguments
    parser = argparse.ArgumentParser(description='Acquire electron tomography tilt series.')
    
    # Allow user to set stage type (deprecated since TEAM Stage removal)
    parser.add_argument('--compustage', '-c', action='store_const', const=True, default=True)
    
    parser.add_argument('-v', '--version', action='version', 
                        version='%(prog)s {}'.format(__version__))
    
    args = parser.parse_args()

    if args.compustage:
        stagetype0 = 'compustage'
        print('Stage type = {}'.format(stagetype0))
    else:
        print('Unknown stage type. Defaulting to compustage')
    
    root = tk.Tk()
    app = STEM_tomo(root)
    root.mainloop()

if __name__ == "__main__":
    main()
