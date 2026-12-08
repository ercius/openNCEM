''' Python script for acquiring STEM data experiments
such as focal series, scanning rotation series, time series and
single images. All data is saved as a Berkeley EMD file. Use
ncempy.read to read these files.

The old version 1.0 used WX python for the GUI. Version 2
now uses tkinter instead.

author: Peter Ercius, percius@lbl.gov
Thanks for Claude 4.1 Opus for helping me build the tkinter GUI in v2.0
'''

version = 2.1 # version number for this program

from pathlib import Path
import os
import uuid
import argparse
import time
import shutil

import tkinter as tk
from tkinter import ttk, filedialog
from PIL import Image, ImageTk
import numpy as np
import h5py

import zmq
import pickle
import threading

# For connections to FEI TEMScripting and TIA
try:
    from comtypes.client import CreateObject
    from comtypes.safearray import safearray_as_ndarray # get data across COM barrier fast
except ImportError:
    print('No microsocpe connections possible')

class Gatan_Client():
    def __init__(self, host='127.0.0.1', port=13579):

        try:
            context = zmq.Context()
            self.ClientSocket = context.socket(zmq.REQ)
            self.ClientSocket.connect('tcp://'+host+':'+str(port))
            print('Connected')
        except ConnectionRefusedError:
            print('Start the Gatan server')
            exit()
        
    def send_traffic(self, message):
        '''
        Sends and receives messages from the server.
        
        Parameters
        ----------
        message : dict
            Message for the server.
        
        Returns
        -------
        response : dict
            Response from the server.
        '''
        self.ClientSocket.send(pickle.dumps(message))
        response = pickle.loads(self.ClientSocket.recv())
        return response
    
class STEM_experiments:
    def __init__(self, root, stage_type='compustage', fourd_camera=False):
        self.distiller_directory = r'y:/' # \\team05-support2\Users\advanced_user\watch
        self.max_bin = 0
        self.II = 0 # integer to put after file names
        self.times = None # acquisition time(s)
        
        # Temporary location to write data to avoid errors
        self.temp_file = r'C:\Documents and Settings\customerservice\temp.emd'
        self.temp_dir = r'C:\Documents and Settings\customerservice'
        
        # The microscope settings as dictionaries
        self.set_a = {}
        self.set_b = {}
        self.set_c = {}
        
        # Information specific to this scope
        self.get_position = self.get_position_compustage
        self.microscope_name = 'TFS FEI'
        self.stage_name = 'compustage'
        
        self.root = root
        self.root.title("STEM Experiments v{}".format(version))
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
        self.image_frame = tk.Frame(main_frame, width=400, height=400, bg='gray90')
        self.image_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(0, 10))
        self.image_frame.pack_propagate(False)
        
        # Initialize image label
        self.image_label = None
        self.load_image()
        
        # Right side - Tabs
        tab_frame = tk.Frame(main_frame, width=350)
        tab_frame.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)
        
        # Create notebook for tabs
        self.notebook = ttk.Notebook(tab_frame)
        self.notebook.pack(fill=tk.BOTH, expand=True)
        
        # Create tabs
        self.setup_tab = ttk.Frame(self.notebook)
        self.acquire_tab = ttk.Frame(self.notebook)
        self.focal_tab = ttk.Frame(self.notebook)
        self.rotate_tab = ttk.Frame(self.notebook)
        self.time_tab = ttk.Frame(self.notebook)
        self.set_tab = ttk.Frame(self.notebook)
        self.fourd_tab = ttk.Frame(self.notebook)
        
        # Add tabs to notebook
        self.notebook.add(self.setup_tab, text="Setup")
        self.notebook.add(self.acquire_tab, text="Acquire")
        self.notebook.add(self.focal_tab, text="Focal")
        self.notebook.add(self.rotate_tab, text="Rotation")
        self.notebook.add(self.time_tab, text="Time")
        self.notebook.add(self.set_tab, text="Set")
        if fourd_camera:
            self.notebook.add(self.fourd_tab, text="4D Camera")
        
        # Configure Setup tab
        self.setup_setup_tab()
        self.setup_acquire_tab()
        self.setup_focal_tab()
        self.setup_rotate_tab()
        self.setup_time_tab()
        self.setup_set_tab()
        self.setup_fourd_tab()
        
        # Connect to the microscope scripting and TIA
        self.on_connect()
        
        self.GatanClient = None
        
    def update_status(self, message):
        """Update the status bar text"""
        self.status_label.config(text=message)
        self.root.update_idletasks()  # Force immediate update
    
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
        
        # Resize to fit the frame better
        image = image.resize((380, 380))#, Image.Resampling.NEAREST)
        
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
    
    def setup_setup_tab(self):
        """Configure the Setup tab"""
        # Create container frame with padding
        container = tk.Frame(self.setup_tab)
        container.pack(padx=20, pady=20, anchor='nw')
        
        # Directory path label and text box
        file_label = tk.Label(container, text="Output directory:")
        file_label.grid(row=0, column=0, sticky='w', padx=(0, 10))
        
        self.input_dir = tk.Entry(container, width=30)
        self.input_dir.grid(row=0, column=1, sticky='ew')
        self.input_dir.insert(0, 'Z:/')

        # Add button to open file dialog
        self.browse_button = tk.Button(container, text="Browse...", 
                                       command=self.browse_directory,
                                       padx=20, pady=10)
        self.browse_button.grid(row=0, column=2, sticky='ew', padx=(10, 0))  # New button in the grid
        
        # Use distiller button
        self._btn_distiller = tk.Button(container, text="Use Distiller", 
                                       command=self.on_use_distiller,
                                       padx=20, pady=10)
        self._btn_distiller.grid(row=1, column=0, sticky='ew', pady=10)
        
        # User name label and text box
        user_label = tk.Label(container, text="User name:")
        user_label.grid(row=2, column=0, sticky='w', padx=(0, 10))
        self.user_name = tk.Entry(container, width=30)
        self.user_name.grid(row=2, column=1, sticky='ew')
        # Sample name label and text box
        sample_label = tk.Label(container, text="Sample name:")
        sample_label.grid(row=3, column=0, sticky='w', padx=(0, 10))
        self.sample_name = tk.Entry(container, width=30)
        self.sample_name.grid(row=3, column=1, sticky='ew')
        # File name index value
        file_index_label = tk.Label(container, text="File name index:")
        file_index_label.grid(row=4, column=0, sticky='w', padx=(0, 10))
        self.file_index = tk.Entry(container, width=30)
        self.file_index.grid(row=4, column=1, sticky='ew')
        self.file_index.insert(0, '0')
        
        # Configure column to expand
        container.columnconfigure(1, weight=1)
    
    def browse_directory(self):
        """Open a file dialog to select a directory"""
        folder_selected = filedialog.askdirectory(initialdir=self.input_dir.get())  # Open the file dialog
        if folder_selected:  # Check if a folder was selected
            self.input_dir.delete(0, tk.END)  # Clear the current entry
            self.input_dir.insert(0, folder_selected)  # Insert the selected folder 
    
    def setup_acquire_tab(self):
        """Configure the Acquire tab"""
        # Create container frame
        container = tk.Frame(self.acquire_tab)
        container.pack(expand=True)
        
        # Overall label
        main_label = tk.Label(container, text="Acquisition Settings", font=('Arial', 12, 'bold'))
        main_label.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 15))
        
        # File name prefix
        prefix_label = tk.Label(container, text="File name prefix:")
        prefix_label.grid(row=1, column=0, sticky='w', padx=(0, 10), pady=5)
        self.prefix_entry = tk.Entry(container, width=30)
        self.prefix_entry.grid(row=1, column=1, sticky='ew', padx=5, pady=5)
        self.prefix_entry.insert(0, "Acquire")  # Set default text
        
        # Dwell time
        dwell_label = tk.Label(container, text="Dwell time (usec):")
        dwell_label.grid(row=2, column=0, sticky='w', padx=(0, 10), pady=5)
        
        self.dwell_entry = tk.Entry(container, width=30)
        self.dwell_entry.grid(row=2, column=1, sticky='ew', padx=5, pady=5)
        self.dwell_entry.insert(0, '1')
        
        # Binning
        binning_label = tk.Label(container, text="Binning:")
        binning_label.grid(row=3, column=0, sticky='w', padx=(0, 10), pady=5)
        
        self.binning_entry = tk.Entry(container, width=30)
        self.binning_entry.grid(row=3, column=1, sticky='ew', padx=5, pady=5)
        self.binning_entry.insert(0, '4')
                
        # Acquire button
        self.acquire_button = tk.Button(container, text="Acquire", 
                                       command=self.onAcquireSingle,
                                       padx=20, pady=10)
        self.acquire_button.grid(row=4, columnspan=2, padx=5, pady=5)
    
    def setup_focal_tab(self):
        """Configure the Focal series tab"""
        # Create container frame
        container = tk.Frame(self.focal_tab)
        container.pack(expand=True)
        
        # Overall label
        main_label = tk.Label(container, text="Focal Series Settings", font=('Arial', 12, 'bold'))
        main_label.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 15))
        
        # File name prefix
        focal_prefix_label = tk.Label(container, text="File name prefix:")
        focal_prefix_label.grid(row=1, column=0, sticky='w', padx=(0, 10), pady=5)
        self.focal_prefix_entry = tk.Entry(container, width=30)
        self.focal_prefix_entry.grid(row=1, column=1, sticky='ew', padx=5, pady=5)
        self.focal_prefix_entry.insert(0, "FocalSeries")  # Set default text
        
        # Dwell time
        focal_dwell_label = tk.Label(container, text="Dwell time (usec):")
        focal_dwell_label.grid(row=2, column=0, sticky='w', padx=(0, 10), pady=5)
        self.focal_dwell_entry = tk.Entry(container, width=30)
        self.focal_dwell_entry.grid(row=2, column=1, sticky='ew', padx=5, pady=5)
        self.focal_dwell_entry.insert(0, '1')
        
        # Binning
        focal_binning_label = tk.Label(container, text="Binning:")
        focal_binning_label.grid(row=3, column=0, sticky='w', padx=(0, 10), pady=5)
        self.focal_binning_entry = tk.Entry(container, width=30)
        self.focal_binning_entry.grid(row=3, column=1, sticky='ew', padx=5, pady=5)
        self.focal_binning_entry.insert(0, '4')
        
        # Number of images
        focal_repeats_label = tk.Label(container, text="Number of images per acquire:")
        focal_repeats_label.grid(row=4, column=0, sticky='w', padx=(0, 10), pady=5)
        self.focal_repeats_entry = tk.Entry(container, width=30)
        self.focal_repeats_entry.grid(row=4, column=1, sticky='ew', padx=5, pady=5)
        self.focal_repeats_entry.insert(0, '1')
        
        # Starting defocus
        focal_start_label = tk.Label(container, text="Start defocus (nm):")
        focal_start_label.grid(row=5, column=0, sticky='w', padx=(0, 10), pady=5)
        self.focal_start_entry = tk.Entry(container, width=30)
        self.focal_start_entry.grid(row=5, column=1, sticky='ew', padx=5, pady=5)
        self.focal_start_entry.insert(0, '-40')
        
        # Focal step
        focal_step_label = tk.Label(container, text="Focal step (nm):")
        focal_step_label.grid(row=6, column=0, sticky='w', padx=(0, 10), pady=5)
        self.focal_step_entry = tk.Entry(container, width=30)
        self.focal_step_entry.grid(row=6, column=1, sticky='ew', padx=5, pady=5)
        self.focal_step_entry.insert(0, '10')
        
        # Number of defoci
        focal_num_label = tk.Label(container, text="Number of defoci:")
        focal_num_label.grid(row=7, column=0, sticky='w', padx=(0, 10), pady=5)
        self.focal_num_entry = tk.Entry(container, width=30)
        self.focal_num_entry.grid(row=7, column=1, sticky='ew', padx=5, pady=5)
        self.focal_num_entry.insert(0, '9')
        
        # Acquire button
        self.focal_acquire_button = tk.Button(container, text="Acquire", 
                                       command=self.onAcquireFocal,
                                       padx=20, pady=10)
        self.focal_acquire_button.grid(row=8, column=0, columnspan=2, padx=5, pady=5)
    
    def setup_rotate_tab(self):
        """Configure the Rotation series tab"""
        # Create container frame
        container = tk.Frame(self.rotate_tab)
        container.pack(expand=True)
        
        # Overall label
        main_label = tk.Label(container, text="Rotation Series Settings", font=('Arial', 12, 'bold'))
        main_label.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 15))
        
        # File name prefix
        rotate_prefix_label = tk.Label(container, text="File name prefix:")
        rotate_prefix_label.grid(row=1, column=0, sticky='w', padx=(0, 10), pady=5)
        self.rotate_prefix_entry = tk.Entry(container, width=30)
        self.rotate_prefix_entry.grid(row=1, column=1, sticky='ew', padx=5, pady=5)
        self.rotate_prefix_entry.insert(0, "Rotation")  # Set default text
        
        # Dwell time
        rotate_dwell_label = tk.Label(container, text="Dwell time (usec):")
        rotate_dwell_label.grid(row=2, column=0, sticky='w', padx=(0, 10), pady=5)
        self.rotate_dwell_entry = tk.Entry(container, width=30)
        self.rotate_dwell_entry.grid(row=2, column=1, sticky='ew', padx=5, pady=5)
        self.rotate_dwell_entry.insert(0, '1')
        
        # Binning
        rotate_binning_label = tk.Label(container, text="Binning:")
        rotate_binning_label.grid(row=3, column=0, sticky='w', padx=(0, 10), pady=5)
        self.rotate_binning_entry = tk.Entry(container, width=30)
        self.rotate_binning_entry.grid(row=3, column=1, sticky='ew', padx=5, pady=5)
        self.rotate_binning_entry.insert(0, '8')
        
        # Number of scan rotations
        # I only allow 0-90 and 0-90-45-135 type series
        # Variable to store selected value
        self.rotation_var = tk.StringVar(value="0, 90")  # Default selection
        rotate_select_label = tk.Label(container, text="Number of images per acquire:")
        rotate_select_label.grid(row=4, column=0, sticky='w', padx=(0, 10), pady=5)
        rotate_select_radio1 = tk.Radiobutton(container, text="0, 90", 
                                              variable=self.rotation_var, value="0, 90")
        rotate_select_radio1.grid(row=5,column=0,sticky='ew', pady=2)
        
        rotate_select_radio2 = tk.Radiobutton(container, text="0, 45, 90, 135", 
                                              variable=self.rotation_var, value="0, 45, 90, 135")
        rotate_select_radio2.grid(row=5,column=1,sticky='ew', pady=2)
        self.rotation_var.set("0, 90")
        
        # Acquire button
        self.rotate_acquire_button = tk.Button(container, text="Acquire", 
                                       command=self.onAcquireDrift,
                                       padx=20, pady=10)
        self.rotate_acquire_button.grid(row=7, column=0, columnspan=2, padx=5, pady=5)
    
    def setup_time_tab(self):
        """Configure the Time series tab"""
        # Create container frame
        container = tk.Frame(self.time_tab)
        container.pack(expand=True)
        
        # Overall label
        main_label = tk.Label(container, text="Time Series Settings", font=('Arial', 12, 'bold'))
        main_label.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 15))
        
        # File name prefix
        time_prefix_label = tk.Label(container, text="File name prefix:")
        time_prefix_label.grid(row=1, column=0, sticky='w', padx=(0, 10), pady=5)
        self.time_prefix_entry = tk.Entry(container, width=30)
        self.time_prefix_entry.grid(row=1, column=1, sticky='ew', padx=5, pady=5)
        self.time_prefix_entry.insert(0, "TimeSeries")  # Set default text
        
        # Dwell time
        time_dwell_label = tk.Label(container, text="Dwell time (usec):")
        time_dwell_label.grid(row=2, column=0, sticky='w', padx=(0, 10), pady=5)
        self.time_dwell_entry = tk.Entry(container, width=30)
        self.time_dwell_entry.grid(row=2, column=1, sticky='ew', padx=5, pady=5)
        self.time_dwell_entry.insert(0, '1')
        
        # Binning
        time_binning_label = tk.Label(container, text="Binning:")
        time_binning_label.grid(row=3, column=0, sticky='w', padx=(0, 10), pady=5)
        self.time_binning_entry = tk.Entry(container, width=30)
        self.time_binning_entry.grid(row=3, column=1, sticky='ew', padx=5, pady=5)
        self.time_binning_entry.insert(0, '8')

        # Number of images
        time_num_label = tk.Label(container, text="Number of images per acquire:")
        time_num_label.grid(row=4, column=0, sticky='w', padx=(0, 10), pady=5)
        self.time_num_entry = tk.Entry(container, width=30)
        self.time_num_entry.grid(row=4, column=1, sticky='ew', padx=5, pady=5)
        self.time_num_entry.insert(0, '3')
        
        # Delay
        time_delay_label = tk.Label(container, text="Time between images (sec)):")
        time_delay_label.grid(row=5, column=0, sticky='w', padx=(0, 10), pady=5)
        self.time_delay_entry = tk.Entry(container, width=30)
        self.time_delay_entry.grid(row=5, column=1, sticky='ew', padx=5, pady=5)
        self.time_delay_entry.insert(0, '0')
        
        # Acquire button
        self.time_acquire_button = tk.Button(container, text="Acquire", 
                                       command=self.onAcquireTimeSeries,
                                       padx=20, pady=10)
        self.time_acquire_button.grid(row=6, column=0, columnspan=2, padx=5, pady=5)
        
    def setup_set_tab(self):
        """Configure the Set tab"""
        # Create container frame
        container = tk.Frame(self.set_tab)
        container.pack(expand=True)
        
        # Overall label
        main_label = tk.Label(container, text="Save and Restore Settings", font=('Arial', 12, 'bold'))
        main_label.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 0))
        
        # STEM Parameters A
        label_set_a = tk.Label(container, text='STEM Parameters A')
        label_set_a.grid(row=1, column=0, sticky='w', padx=5, pady=0)
        self.label_set_a_name = tk.Entry(container, width=20)
        self.label_set_a_name.insert(0, 'HAADF')
        self.label_set_a_name.grid(row=2, column=0, sticky='ew', padx=5, pady=0)
        self.button_set_a_set = tk.Button(container, text='A: Set', command=lambda: self.on_set_set('A'))
        self.button_set_a_set.grid(row=2, column=1, padx=5, pady=0)
        self.button_set_a_set_acq = tk.Button(container, text='A: Set + Acquire', command=lambda: self.on_set_set_acq('A'))
        self.button_set_a_set_acq.grid(row=2, column=2, padx=5, pady=0)
        self.button_set_a_set['state'] = 'disabled'
        self.button_set_a_set_acq ['state'] = 'disabled'
        # self.button_set_a_set['fg'] = 'green'
        # self.button_set_a_set['activebackground'] = 'green'
        
        # STEM Parameters B
        label_set_b = tk.Label(container, text='STEM Parameters B')
        label_set_b.grid(row=3, column=0, sticky='w', padx=5, pady=0)
        self.label_set_b_name = tk.Entry(container, width=20)
        self.label_set_b_name.insert(0, 'LAADF')
        self.label_set_b_name.grid(row=4, column=0, sticky='ew', padx=5, pady=0)
        self.button_set_b_set = tk.Button(container, text='B: Set', command=lambda: self.on_set_set('B'))
        self.button_set_b_set.grid(row=4, column=1, padx=5, pady=0)
        self.button_set_b_set_acq = tk.Button(container, text='B: Set + Acquire', command=lambda: self.on_set_set_acq('B'))
        self.button_set_b_set_acq.grid(row=4, column=2, padx=5, pady=0)
        self.button_set_b_set['state'] = 'disabled'
        self.button_set_b_set_acq ['state'] = 'disabled'
        
        # STEM Parameters C
        label_set_c = tk.Label(container, text='STEM Parameters C')
        label_set_c.grid(row=5, column=0, sticky='w', padx=5, pady=0)
        self.label_set_c_name = tk.Entry(container, width=20)
        self.label_set_c_name.insert(0, '4D Camera')
        self.label_set_c_name.grid(row=6, column=0, sticky='ew', padx=5, pady=0)
        self.button_set_c_set = tk.Button(container, text='C: Set', command=lambda: self.on_set_set('C'))
        self.button_set_c_set.grid(row=6, column=1, padx=5, pady=0)
        self.button_set_c_set_acq = tk.Button(container, text='C: Set + Acquire', command=lambda: self.on_set_set_acq('C'))
        self.button_set_c_set_acq.grid(row=6, column=2, padx=5, pady=0)
        self.button_set_c_set['state'] = 'disabled'
        self.button_set_c_set_acq ['state'] = 'disabled'
        
        # Buttons to save the parameters
        # Save current settings section
        label_save_set = tk.Label(container, text='Save current settings as', font=('Arial', 12, 'bold'))
        label_save_set.grid(row=7, column=0, sticky='w', padx=5, pady=(10, 5))  # Extra top padding to separate sections

        self.button_set_a_save = tk.Button(container, text='A: Save', command=lambda: self.on_set_save('A'))
        self.button_set_a_save.grid(row=8, column=0, padx=5, pady=2)

        self.button_set_b_save = tk.Button(container, text='B: Save', command=lambda: self.on_set_save('B'))
        self.button_set_b_save.grid(row=8, column=1, padx=5, pady=2)

        self.button_set_c_save = tk.Button(container, text='C: Save', command=lambda: self.on_set_save('C'))
        self.button_set_c_save.grid(row=8, column=2, padx=5, pady=2)
    
    def setup_fourd_tab(self):
        """Configure the 4D Camera acquisition tab"""
        container = tk.Frame(self.fourd_tab)
        container.pack(expand=True, padx=10, pady=10)

        main_label = tk.Label(container, text="4D Camera Settings", font=('Arial', 12, 'bold'))
        main_label.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 8))

        # --- Connection ---
        conn_label = tk.Label(container, text="Connection", font=('Arial', 10, 'bold'))
        conn_label.grid(row=1, column=0, columnspan=2, sticky='w', pady=(0, 3))

        tk.Label(container, text="Host:").grid(row=2, column=0, sticky='w', padx=(0, 10), pady=2)
        self.fourd_host_entry = tk.Entry(container, width=22)
        self.fourd_host_entry.grid(row=2, column=1, sticky='ew', padx=5, pady=2)
        self.fourd_host_entry.insert(0, '127.0.0.1')

        tk.Label(container, text="Port:").grid(row=3, column=0, sticky='w', padx=(0, 10), pady=2)
        self.fourd_port_entry = tk.Entry(container, width=22)
        self.fourd_port_entry.grid(row=3, column=1, sticky='ew', padx=5, pady=2)
        self.fourd_port_entry.insert(0, '13579')

        self.fourd_connect_button = tk.Button(container, text="Connect",
                                              command=self.on_fourd_connect, padx=10, pady=4)
        self.fourd_connect_button.grid(row=4, column=0, columnspan=2, pady=4)

        self.fourd_conn_status = tk.Label(container, text="Not connected", fg='red')
        self.fourd_conn_status.grid(row=5, column=0, columnspan=2, pady=2)

        # --- Mode switch ---
        self.fourd_set_gatan_btn = tk.Button(container, text="Set Gatan",
                                             command=self.on_fourd_set_gatan,
                                             padx=8, pady=4, state='disabled')
        self.fourd_set_gatan_btn.grid(row=6, column=0, padx=4, pady=4)

        self.fourd_set_tia_btn = tk.Button(container, text="Set TIA",
                                           command=self.on_fourd_set_tia,
                                           padx=8, pady=4, state='disabled')
        self.fourd_set_tia_btn.grid(row=6, column=1, padx=4, pady=4)

        # --- 4D Scan Parameters ---
        tk.Label(container, text="4D Scan Parameters", font=('Arial', 10, 'bold')).grid(
            row=7, column=0, columnspan=2, sticky='w', pady=(8, 3))

        tk.Label(container, text="Width (pixels):").grid(row=8, column=0, sticky='w', padx=(0, 10), pady=2)
        self.foud4_width_entry = tk.Entry(container, width=22)
        self.foud4_width_entry.grid(row=8, column=1, sticky='ew', padx=5, pady=2)
        self.foud4_width_entry.insert(0, '128')

        tk.Label(container, text="Height (pixels):").grid(row=9, column=0, sticky='w', padx=(0, 10), pady=2)
        self.foud4_height_entry = tk.Entry(container, width=22)
        self.foud4_height_entry.grid(row=9, column=1, sticky='ew', padx=5, pady=2)
        self.foud4_height_entry.insert(0, '128')

        tk.Label(container, text="nread:").grid(row=10, column=0, sticky='w', padx=(0, 10), pady=2)
        self.fourd_nread_entry = tk.Entry(container, width=22)
        self.fourd_nread_entry.grid(row=10, column=1, sticky='ew', padx=5, pady=2)
        self.fourd_nread_entry.insert(0, '1')

        tk.Label(container, text="Rotation (deg):").grid(row=11, column=0, sticky='w', padx=(0, 10), pady=2)
        self.fourd_rotation_entry = tk.Entry(container, width=22)
        self.fourd_rotation_entry.grid(row=11, column=1, sticky='ew', padx=5, pady=2)
        self.fourd_rotation_entry.insert(0, '0')

        self.fourd_set_c_btn = tk.Button(container, text="Set C (camera settings)",
                                          command=lambda: self.on_set_set('C'),
                                          padx=10, pady=4)
        self.fourd_set_c_btn.grid(row=12, column=0, columnspan=2, pady=5)

        self.fourd_acquire_4d_btn = tk.Button(container, text="Acquire 4D Scan",
                                              command=self.on_acquire_4dcamera,
                                              padx=10, pady=4, state='disabled')
        self.fourd_acquire_4d_btn.grid(row=13, column=0, columnspan=2, pady=5)

        # --- STEM Scan Parameters ---
        tk.Label(container, text="STEM Scan Parameters", font=('Arial', 10, 'bold')).grid(
            row=14, column=0, columnspan=2, sticky='w', pady=(8, 3))

        tk.Label(container, text="Dwell time (usec):").grid(row=15, column=0, sticky='w', padx=(0, 10), pady=2)
        self.fourd_dwell_entry = tk.Entry(container, width=22)
        self.fourd_dwell_entry.grid(row=15, column=1, sticky='ew', padx=5, pady=2)
        self.fourd_dwell_entry.insert(0, '10')

        tk.Label(container, text="Signal index:").grid(row=16, column=0, sticky='w', padx=(0, 10), pady=2)
        self.fourd_signal_entry = tk.Entry(container, width=22)
        self.fourd_signal_entry.grid(row=16, column=1, sticky='ew', padx=5, pady=2)
        self.fourd_signal_entry.insert(0, '0')

        self.fourd_acquire_stem_btn = tk.Button(container, text="Acquire STEM Scan",
                                                command=self.on_acquire_stem_from_gatan,
                                                padx=10, pady=4, state='disabled')
        self.fourd_acquire_stem_btn.grid(row=17, column=0, columnspan=2, pady=5)
    
    def on_set_set(self, which):
        """ Sets the stored camera length, diffraction alignment, contrast, brightness """
        lbl = which
        if 'A' in lbl:
            cur_set = self.setA
        elif 'B' in lbl:
            cur_set = self.setB
        elif 'C' in lbl:
            cur_set = self.setC
        
        if 'CL' in cur_set:
            self.Proj.CameraLengthIndex = cur_set['CL']
            temp = self.Proj.DiffractionShift
            temp.X = cur_set['diff'][0]
            temp.y = cur_set['diff'][1]
            self.Proj.DiffractionShift = temp
            self.detector0.Info.Contrast = cur_set['contrast']
            self.detector0.Info.Brightness = cur_set['brightness']
        else:
            print('Invalid STEM settings')
        
    def on_set_set_acq(self, which):
        """ Sets the camera length, diffraction alignment, contrast, brightness and acquires a single image"""
        self.on_set_set(which)
        time.sleep(0.5)
        self.onAcquireSingle()
        
    def on_set_save(self, which):
        """ Stores the camera length, diffraction alignment, contrast, brightness """
        lbl = which
        
        cur_set = {'CL':self.Proj.CameraLengthIndex,
                   'diff':(self.Proj.DiffractionShift.X, self.Proj.DiffractionShift.Y),
                   'contrast':self.detector0.Info.Contrast,
                   'brightness':self.detector0.Info.Brightness}
        if 'A' in lbl:
            self.setA = cur_set
            self.button_set_a_set['state'] = 'normal'
            self.button_set_a_set.config(state='normal')
            self.button_set_a_set_acq ['state'] = 'normal'
        elif 'B' in lbl:
            self.setB = cur_set
            self.button_set_b_set['state'] = 'normal'
            self.button_set_b_set_acq ['state'] = 'normal'
        elif 'C' in lbl:
            self.setC = cur_set
            self.button_set_c_set['state'] = 'normal'
            self.button_set_c_set_acq ['state'] = 'normal'

    def get_position_compustage(self):
        ''' Get compustage position

        '''
        stageObj = self.Stage.Position
        posArray = (stageObj.X,stageObj.Y,stageObj.Z,stageObj.A,stageObj.B)
        return posArray

    # --- 4D Camera tab handlers ---

    def on_fourd_connect(self):
        """Connect to the Gatan zmq server using host/port from the UI."""
        host = self.fourd_host_entry.get()
        port = int(self.fourd_port_entry.get())
        try:
            self.GatanClient = Gatan_Client(host=host, port=port)
            self.fourd_conn_status.config(text="Connected to {}:{}".format(host, port), fg='green')
            for btn in (self.fourd_set_gatan_btn, self.fourd_set_tia_btn,
                        self.fourd_acquire_4d_btn, self.fourd_acquire_stem_btn):
                btn.config(state='normal')
            self.update_status('Connected to Gatan server at {}:{}'.format(host, port))
        except Exception as e:
            self.fourd_conn_status.config(text="Connection failed", fg='red')
            self.update_status('Gatan server connection failed: {}'.format(str(e)))

    def on_fourd_set_gatan(self):
        """Send set_gatan command to switch the microscope UI to Gatan mode."""
        if self.GatanClient is None:
            return
        try:
            response = self.GatanClient.send_traffic(('set_gatan', None))
            self.update_status('Switched to Gatan mode')
        except Exception as e:
            self.update_status('Set Gatan failed: {}'.format(str(e)))

    def on_fourd_set_tia(self):
        """Send set_tia command to switch the microscope UI to TIA mode."""
        if self.GatanClient is None:
            return
        try:
            response = self.GatanClient.send_traffic(('set_tia', None))
            self.update_status('Switched to TIA mode')
        except Exception as e:
            self.update_status('Set TIA failed: {}'.format(str(e)))

    def on_acquire_4dcamera(self):
        """Start a 4D Camera scan acquisition in a background thread."""
        if self.GatanClient is None:
            return
        params = {
            'pwidth': int(self.foud4_width_entry.get()),
            'pheight': int(self.foud4_height_entry.get()),
            'nread': int(self.fourd_nread_entry.get()),
            'rotation': float(self.fourd_rotation_entry.get()),
        }
        self.fourd_acquire_4d_btn.config(state='disabled')
        self.update_status('Acquiring 4D Camera scan...')
        threading.Thread(target=self._acquire_4dcamera_thread, args=(params,), daemon=True).start()

    def _acquire_4dcamera_thread(self, params):
        """Worker thread for 4D Camera acquisition."""
        try:
            response = self.GatanClient.send_traffic(('acquire_4dcamera_scan', params))
            if response.get('error'):
                self.root.after(0, self.update_status,
                                '4D scan error: {}'.format(response['error']))
            else:
                data, metadata = response['reply_data']
                self.root.after(0, self.update_status,
                                '4D scan complete. Shape: {}'.format(data.shape))
        except Exception as e:
            self.root.after(0, self.update_status, '4D scan failed: {}'.format(str(e)))
        finally:
            self.root.after(0, lambda: self.fourd_acquire_4d_btn.config(state='normal'))

    def on_acquire_stem_from_gatan(self):
        """Start a HAADF-STEM acquisition via the Gatan server in a background thread."""
        if self.GatanClient is None:
            return
        params = {
            'pwidth': int(self.foud4_width_entry.get()),
            'pheight': int(self.foud4_height_entry.get()),
            'dwell_time': float(self.fourd_dwell_entry.get()) * 1e-6,
            'rotation': float(self.fourd_rotation_entry.get()),
            'signal_index': int(self.fourd_signal_entry.get()),
        }
        self.fourd_acquire_stem_btn.config(state='disabled')
        self.update_status('Acquiring STEM scan via Gatan...')
        threading.Thread(target=self._acquire_stem_gatan_thread, args=(params,), daemon=True).start()

    def _acquire_stem_gatan_thread(self, params):
        """Worker thread for Gatan STEM scan acquisition."""
        try:
            response = self.GatanClient.send_traffic(('acquire_stem_scan', params))
            if response.get('error'):
                self.root.after(0, self.update_status,
                                'STEM scan error: {}'.format(response['error']))
            else:
                data, metadata = response['reply_data']
                self.root.after(0, self.display_array, data)
                self.root.after(0, self.update_status,
                                'STEM scan complete. Shape: {}'.format(data.shape))
        except Exception as e:
            self.root.after(0, self.update_status, 'STEM scan failed: {}'.format(str(e)))
        finally:
            self.root.after(0, lambda: self.fourd_acquire_stem_btn.config(state='normal'))

    def on_use_distiller(self):
        from datetime import date
        print('Use Distiller directory. Sub-directories are allowed.')
        new_dir = os.path.join(self.distiller_directory, str(date.today()))
        self.input_dir.delete(0, tk.END)
        self.input_dir.insert(0, new_dir)
        if not os.path.isdir(new_dir):
            os.mkdir(new_dir)
    
    def on_connect(self):
        """ Connects to the microscope, TIA scanning software
        
        
        """
        # connect using comtypes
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
            self.Stage = self._microscope.Stage #FEI stage. Not needed for TEAM Stage
            
            self.detector0 = self.Acq.Detectors(0) #older pythoncom versions might require square brackets []
        except:
            print('Connections to microscope interfaces failed.')
            raise

        # Add the detector
        self._microscope.Acquisition.AddAcqDevice(self.detector0)
        
        self.determineMaxBinning()
    
    def setStemAcqVals(self):
        """ Set the STEM acquisition values in the self.myStemAcqParams object.
        """
        self.myStemAcqParams = self.Acq.Detectors.AcqParams
        self.myStemAcqParams.Binning = self.Bin
        self.myStemAcqParams.ImageSize = 0 #self._microscope.ACQIMAGESIZE_FULL
        self.myStemAcqParams.DwellTime = self.Dwell
        self.Acq.Detectors.AcqParams = self.myStemAcqParams
    
    def setStemSearchVals(self):
        self.myStemSearchParams = self.Acq.Detectors.AcqParams
        self.myStemSearchParams.Binning = 8
        self.myStemSearchParams.ImageSize = 0 # self._microscope.ACQIMAGESIZE_FULL
        self.myStemSearchParams.DwellTime = 2e-6
        self.Acq.Detectors.AcqParams = self.myStemSearchParams
        
    def getUsrAcqVals(self, exType):
        """ Retrieves the user acquisition values for each experiment type
        
        Parameters
        ----------
        exType : str
            The experiment type to retrieve the values from.
        
        
        """
        
        if exType == 'drift':
            self.rotSetting = self.rotation_var.get()
            self.Fprefix = self.rotate_prefix_entry.get()
            self.Dwell = float(self.rotate_dwell_entry.get()) * 1e-6 #Change to microseconds
            self.Bin = int(self.rotate_binning_entry.get())
        elif exType == 'timeseries':
            self.Fprefix = self.time_prefix_entry.get()
            self.Rep = int(self.time_num_entry.get())
            self.Del = int(self.time_delay_entry.get())
            self.Dwell = float(self.time_dwell_entry.get()) * 1e-6 #Change to microseconds
            self.Bin = int(self.time_binning_entry.get())
        elif exType == 'single':
            self.Fprefix = self.prefix_entry.get()
            self.Dwell = float(self.dwell_entry.get()) * 1e-6 #Change to microseconds
            self.Bin = int(self.binning_entry.get())
        elif exType == 'focalseries':
            self.Fprefix = self.focal_prefix_entry.get()
            self.Dwell = float(self.focal_dwell_entry.get()) * 1e-6 #Change to microseconds
            self.Bin = int(self.focal_binning_entry.get())
            self.numDF = int(self.focal_num_entry.get())
            self.numPerDF = int(self.focal_repeats_entry.get())
            self.stepDF = int(self.focal_step_entry.get()) * 1e-9 # change to meters
            
            self.Rep = int(self.numDF * self.numPerDF)
            
        self.expectedImageShape = (self.maxBin/self.Bin,self.maxBin/self.Bin)
    
    def onAcquireSingle(self):
        """ Acquire a single image """
        self.getUsrAcqVals('single')
        self.setStemAcqVals()
        self.Rep = 1 # only 1 image will be acquired
        
        self.initializeEMDFile(exType = 'single')
        
        # Acquire a single image
        self.acquireImages()
        self.times = time.time()
        # Save the data to the file
        self.writeEMDdata('single')
        
        self.update_status('Finished single acquisition...')
        
    def onAcquireFocal(self):
        """ Acquire a STEM focal series"""
        self.getUsrAcqVals('focalseries')
        self.setStemAcqVals()
        
        # Setup focal series list
        initialDF = self.Proj.Defocus
        self.dfList = (np.arange(self.numDF)-(self.numDF-1)/2)*self.stepDF + initialDF
        self.initializeEMDFile(exType = 'focalseries')

        if self.numPerDF > 1:
            dataArray = np.zeros((self.numDF,self.numPerDF,self.expectedImageShape[0],self.expectedImageShape[1]),dtype='<u2')
        else:
            dataArray = np.zeros((self.numDF,self.expectedImageShape[0],self.expectedImageShape[1]),dtype='<u2')
        acqTimes = np.zeros((self.Rep,))
        
        for ii,df in enumerate(self.dfList):
                               
            # Set the defocus value
            self.Proj.Defocus = df
            self.update_status('Defocus: #{} of {}'.format(ii,self.numDF))
            # print('Defocus # {} of {} - Acquire at focus: {} nm'.format(ii, numDF, np.round(df*1e9)))

            for jj in range(self.numPerDF):
                # Update the GUI
                self.update_status('Image #{} of {} at defocus {} nm'.format(ii+1, int(self.numDF), np.round(1e9*df)))
                self.acquireImages()
                if self.numPerDF > 1:
                    dataArray[ii,jj,:,:] = self.imageData
                else:
                    dataArray[ii,:,:] = self.imageData
            
            acqTimes[ii] = self.acqTime
        
        self.Proj.Defocus = initialDF
        self.imageData = dataArray
        self.times = acqTimes
    
        # Save the data to the file
        self.writeEMDdata('focalseries')
        
        del dataArray
        
        self.update_status('Finished focal series acquisition...')
    
    def onAcquireTimeSeries(self):
        ''' Acquire a STEM time series
        
        '''
        self.getUsrAcqVals('timeseries')
        self.setStemAcqVals()
        
        self.initializeEMDFile(exType = 'timeseries')
        
        dataArray = np.zeros((self.Rep,self.expectedImageShape[0],self.expectedImageShape[1]), dtype='<u2')
        acqTimes = np.zeros((self.Rep,))
        for ii in range(self.Rep):
            self.acquireImages()
            dataArray[ii,:,:] = self.imageData
            acqTimes[ii] = self.acqTime
            time.sleep(self.Del)
            
        self.imageData = dataArray
        self.times = acqTimes
    
        # Save the data to the file
        self.writeEMDdata('timeseries')
        
        del dataArray
        
        self.update_status('Finished time series acquisition...')

    def onAcquireDrift(self):
        ''' Acquire a set of images with different
        STEM rotation angles. This is useful for drift correction.
        Options are 0, 90 or 0, 45, 90, 135 degrees
        
        '''
        
        self.getUsrAcqVals('drift')
        self.setStemAcqVals()
        
        #Create a STEM rotation array
        rot0 = self.Ill.StemRotation # Current STEM rotation
        rotNum = self.rotSetting
        print(rotNum)
        if rotNum == '0, 90': # 2 rotations is selected
            rotArray = rot0 + np.array([ii * np.pi / 180. for  ii in (0, 90)])
            self.Rep = 2
        elif rotNum == '0, 45, 90, 135': # 4 rotations is selected
            rotArray = rot0 + np.array([ii * np.pi/180 for ii in (0, 45, 90, 135)]) #  0, 45, 90, 135
            self.Rep = 4
        else:
            self.Rep = 1
            rotArray = rot0 * np.ones((1, ))
        
        self.initializeEMDFile(exType = 'drift')
        
        dataArray = np.zeros((self.Rep,self.expectedImageShape[0],self.expectedImageShape[1]),dtype='<u2')
        acqTimes = np.zeros((self.Rep,))
        print(rotArray)
        for ii, r in enumerate(rotArray):
            self.Ill.StemRotation = r
            self.acquireImages()
            acqTimes[ii] = self.acqTime
            dataArray[ii,:,:] = self.imageData
            
        self.imageData = dataArray
        self.times = acqTimes
        
        # Reset the STEM rotation angle
        self.Ill.StemRotation = rot0
        
        # Save the data to the file
        self.writeEMDdata('drift')
        del dataArray
        
        self.update_status('Finished scan rotation acquisition...')
    
    def get_position_compustage(self):
        ''' Get compustage position
        
        '''
        stageObj = self.Stage.Position
        posArray = (stageObj.X,stageObj.Y,stageObj.Z,stageObj.A,stageObj.B)
        return posArray
    
    def getPixelSize(self):
        """ Get the pixel calibration from TIA. This is in meters.
        
        Note: Getting the images calX and calY does not always work. Its better to
        get the scanning server scan resolution.
        """
        self.calX = self.TIA.ScanningServer().ScanResolution # in meters
        self.calY = self.TIA.ScanningServer().ScanResolution
        
    def determineMaxBinning(self):
        """ Acquire an image. The resulting image size provides 
        the image size with binning == 1. """
        print('Determine maximum STEM binning')
        
        # Stop and ongiong acquisition
        self.stopAcqusition()
        self.Ill.BeamBlanked = True
        
        # Acquire a quick image
        self.setStemSearchVals()
        acquiredImageSet = self.Acq.AcquireImages()

        with safearray_as_ndarray:
                imageData = acquiredImageSet(0).AsSafeArray # get data as ndarray
        
        sh = imageData.shape
        
        self.maxBin = sh[0] * self.myStemSearchParams.Binning
        
    def stopAcqusition(self):
        if self.TIA.AcquisitionManager().isAcquiring:
            self.TIA.AcquisitionManager().Stop()
        
    def initializeEMDFile(self, exType):
        ''' Initialize the file and tags for HDF5 / EMD file format
        
        '''    
        # print('Init temporary file')
        
        with h5py.File(self.temp_file, 'w') as f:
            dataroot = f.create_group('data')
            
            dataTop = dataroot.create_group(exType)
            dataTop.attrs['uuid'] = str(uuid.uuid1())
            dataTop.attrs['STEMexperiments_version'] = str(version)
            
            if exType == 'drift':
                dataTop.attrs['rotSetting'] = self.rotSetting
                if self.rotSetting == 0:
                    dataTop.attrs['rotations'] = [0, 90]
                elif self.rotSetting == 1:
                    dataTop.attrs['rotations'] = [0, 45, 90, 135]
                else:
                    dataTop.attrs['rotations'] = 'none'
            elif exType == 'timeseries':
                dataTop.attrs['number images'] = self.Rep
                dataTop.attrs['delay time'] = self.Del
            elif exType == 'focalseries':
                dataTop.attrs['number images'] = self.Rep
                dataTop.attrs['number defocus'] = self.numDF
                dataTop.attrs['number per defocus'] = self.numPerDF
            
            pix = self.maxBin/self.Bin
            
            # Create dataset with correct shape
            if exType == 'single':
                sh = (pix, pix)
                maxsh = (pix, pix)
                chunks = (pix, pix)
            elif exType == 'focalseries':
                if self.numPerDF > 1:
                    sh = (self.numDF, self.numPerDF, pix, pix)
                    maxsh = (self.numDF, self.numPerDF, pix, pix)
                    chunks = (1, 1, pix, pix)
                else:
                    sh = (self.numDF, pix, pix)
                    maxsh = (self.numDF, pix, pix)
                    chunks = (1, pix, pix)
            else:
                sh = (self.Rep, pix, pix)
                maxsh = (self.Rep, pix, pix)
                chunks = (1, pix, pix)

            # Initialize the data set
            dataTop.create_dataset('data',sh,'<u2',maxshape=maxsh,chunks=chunks)
            
            # Create the EMD dimension datasets
            _ = self.createDims(dataTop, exType, pix)
            
            microscope = f.create_group('microscope')
            microscope.attrs['microscope name'] = self.microscope_name
            microscope.attrs['high tension'] = self._microscope.Gun.HTValue
            microscope.attrs['spot size'] = self.Ill.SpotsizeIndex
            microscope.attrs['magnification'] = self.Ill.StemMagnification
            microscope.attrs['probe defocus'] = self.Ill.ProbeDefocus
            microscope.attrs['defocus'] = self.Proj.Defocus
            microscope.attrs['convergence angle'] = self.Ill.ConvergenceAngle
            microscope.attrs['camera length'] = self.Proj.CameraLength
            microscope.attrs['camera length index'] = self.Proj.CameraLengthIndex
            microscope.attrs['binning'] = self.Bin
            microscope.attrs['dwell time'] = self.Dwell
            microscope.attrs['stage type'] = self.stage_name
            microscope.attrs['stage position'] = self.get_position()
            microscope.attrs['condenser stigmator'] = (self.Ill.CondenserStigmator.X, self.Ill.CondenserStigmator.Y)
            microscope.attrs['stem rotation'] = self.Ill.StemRotation
            microscope.attrs['mode'] = self.create_mode_string()

            user = f.create_group('user')
            user.attrs['user name'] = self.user_name.get()
            
            sample = f.create_group('sample')
            sample.attrs['sample name'] = self.sample_name.get()
            
        # Close the file
    
    def create_mode_string(self):
        """Build a mode string. This has information about the
        scanning mode: STEM or TEM
        illumination mode: microprobe or nanoprobe
        projection mode: image or diffraction
        projection submode: only SA is currently supported
        """
        mode = ''
        if self._microscope.InstrumentModeControl.InstrumentMode == 1:
            mode += 'STEM'
        elif self._microscope.InstrumentModeControl.InstrumentMode == 0:
            mode += 'TEM'
        
        if self._microscope.Illumination.Mode == 0:
            mode += ' nanoprobe'
        elif self._microscope.Illumination.Mode == 1:
            mode += ' microprobe'

        if self._microscope.Projection.Mode == 2:
            mode += ' diffraction'
        elif self._microscope.Projection.Mode == 1:
            mode += ' image'

        if self._microscope.Projection.SubMode == 6:
            mode += ' SA'
        else:
            print('Unknown Projection SubMode')

        print('mode = {}'.format(mode))
        return mode

    def createDims(self, dataTop, exType, pix):
        
        if exType == 'single':
            dim2 = dataTop.create_dataset('dim2',(pix,),'f')
            dim2.attrs['name'] = np.string_('X')
            dim2.attrs['units'] = np.string_('n_m')
            dim1 = dataTop.create_dataset('dim1',(pix,),'f')
            dim1.attrs['name'] = np.string_('Y')
            dim1.attrs['units'] = np.string_('n_m')
            #dims = (dim1,dim2)
        elif exType == 'focalseries':
            if self.numPerDF > 1:
                dim4 = dataTop.create_dataset('dim4',(pix,),'f')
                dim4.attrs['name'] = np.string_('X')
                dim4.attrs['units'] = np.string_('n_m')
                dim3 = dataTop.create_dataset('dim3',(pix,),'f')
                dim3.attrs['name'] = np.string_('Y')
                dim3.attrs['units'] = np.string_('n_m')
            else:
                dim3 = dataTop.create_dataset('dim3', (pix,), 'f')
                dim3.attrs['name'] = np.string_('X')
                dim3.attrs['units'] = np.string_('n_m')
                dim2 = dataTop.create_dataset('dim2', (pix,), 'f')
                dim2.attrs['name'] = np.string_('Y')
                dim2.attrs['units'] = np.string_('n_m')
        else:
            dim3 = dataTop.create_dataset('dim3',(pix,),'f')
            dim3.attrs['name'] = np.string_('X')
            dim3.attrs['units'] = np.string_('n_m')
            dim2 = dataTop.create_dataset('dim2',(pix,),'f')
            dim2.attrs['name'] = np.string_('Y')
            dim2.attrs['units'] = np.string_('n_m')
            
        if exType == 'drift':
            dim1 = dataTop.create_dataset('dim1',(self.Rep,),'f')
            dim1.attrs['name'] = np.string_('STEM rotation')
            dim1.attrs['units'] = np.string_('deg')
        elif exType == 'timeseries':
            dim1 = dataTop.create_dataset('dim1',(self.Rep,),'f')
            dim1.attrs['name'] = np.string_('time')
            dim1.attrs['units'] = np.string_('sec')
        elif exType == 'focalseries':
            if self.numPerDF > 1:
                dim1 = dataTop.create_dataset('dim1',(self.numDF,),'f')
                dim1.attrs['name'] = np.string_('defocus')
                dim1.attrs['units'] = np.string_('n_m')
                dim2 = dataTop.create_dataset('dim2',(self.numPerDF,),'f')
                dim2.attrs['name'] = np.string_('')
                dim2.attrs['units'] = np.string_('')
            else:
                dim1 = dataTop.create_dataset('dim1',(self.numDF,),'f')
                dim1.attrs['name'] = np.string_('defocus')
                dim1.attrs['units'] = np.string_('n_m')

        return 1
    
    def writeEMDdata(self, exType):
        with h5py.File(self.temp_file, 'a') as f:
            dataroot = f['data']
            dataTop = dataroot[exType]
            dims = [dataTop['dim1'], dataTop['dim2']]
            try:
                # Get third dim if it exists
                dims.append(dataTop['dim3'])
            except:
                pass
            try:
                # Get fourth dim if it exists
                dims.append(dataTop['dim4'])
            except:
                pass
                
            dset = dataTop['data']
            
            imageShape = self.imageData.shape[-2:]
            xdim = np.linspace(0,(imageShape[0]-1)*self.calX*1e9,imageShape[0]) #multiply by 1e9 for nanometers
            ydim = np.linspace(0,(imageShape[1]-1)*self.calY*1e9,imageShape[1])
            dims[-1][:] = xdim
            dims[-2][:] = ydim
            
            # Add as attribute so loading in Fiji provides pixel size
            # Note: Must be 3D so set the first element to 1
            fiji_element_size = (1, self.calY*1e6, self.calX*1e6)
            
            if len(dims) > 2:
                if exType == 'drift':
                    if self.rotSetting == 0:
                        dims[0][:] = (0, 90)
                        fiji_element_size = (90, self.calY*1e6, self.calX*1e6)
                    elif self.rotSetting == 1:
                        dims[0][:] = (0, 45, 90, 135)
                    fiji_element_size = (45, self.calY*1e6, self.calX*1e6)
                elif exType == 'timeseries':
                    tt = self.times - self.times[0] # relative times
                    dims[0][:] = tt
                    fiji_element_size = (tt[1], self.calY*1e6, self.calX*1e6)
                elif exType == 'focalseries':
                    dims[0][:] = self.dfList
                    if self.numPerDF > 1:
                        dims[1][:] = range(self.numPerDF)
                    # Fiji only reads 3 elements from this attribute
                    fiji_element_size = (self.dfList[1] - self.dfList[0],
                                        self.calY*1e6, self.calX*1e6)
            
            # Write the acquisition times as a data set
            dataTop.create_dataset('acquisition times', data = self.times)
            
            # Create the dimension scales and attach them
            #for ii, d in enumerate(dims):
            #    d.make_scale(name=d.attrs['name'])
            #    dataTop.dims[ii].attach_scale(d)
            
            self.update_status('Writing image(s)...')
            dset[:] = self.imageData
            
            # Create an attribute for easy loading into Fiji using HDF5 import
            dset.attrs['element_size_um'] = np.asarray(fiji_element_size).astype(np.float32)
            #print('Fiji attribute added = {}'.format(fiji_element_size))
                        
            # OR Write element size for simple Fiji loading (1, 1, y, x)
            # if len(dims) == 3:
            #    dset.attrs['element_size_um'] = (1.0, 
            #                                      self.calY*1e6, self.calX*1e6)
            # if len(dims) == 4:
            #    dset.attrs['element_size_um'] = (1.0, 1.0, 
            #                                     self.calY*1e6, self.calX*1e6)
            
            # Set the data as a valid EMD data set version 0.1
            dataTop.attrs['version_major'] = 0
            dataTop.attrs['version_minor'] = 1
            dataTop.attrs['emd_group_type'] = 1
            
        self.imageData = 0 # set the image data to 0 to free memory
        
        time.sleep(0.1)
        
        # Copy the temporary file to the final location
        # Catch issues where file might be over written
        self.Fdir = self.input_dir.get()
        self.II = int(self.file_index.get())
        self.fullName = os.path.join(self.Fdir, '{}_{:04}.emd'.format(self.Fprefix, self.II))
        print(os.path.join(self.Fdir, self.Fprefix + '_{:04}.emd'.format(self.II)))
        try:
            if os.path.exists(self.fullName): # in case file exists
                while os.path.exists(self.fullName): # add 1 to index until file does not exist
                    print('Warning. File with index {} exists.'.format(self.II))
                    self.II += 1
                    self.fullName = self.Fdir + os.sep + self.Fprefix + '_{:04}.emd'.format(self.II)
            remote_temp_name = self.Fdir + os.sep + self.Fprefix + '_{:04}.bak'.format(self.II) # temp file for Distiller compatibility
            print('copy {} to {}'.format(self.temp_file, self.fullName))
            shutil.copy(self.temp_file, remote_temp_name) # First copy remotely with .bak ending (ignored by Distiller)
            time.sleep(0.1)
            shutil.copy(remote_temp_name, self.fullName) # rename to final image name with .emd in the name (seen by Distiller)
            os.remove(remote_temp_name) # delete the temporary file
        except: # in case file is not written properly
            emergency_out = self.temp_dir + os.sep + self.Fprefix + '_{:04}.emd'.format(self.II)
            shutil.copy(self.temp_file, emergency_out)
            print('File write failed. Backup file at: {}'.format(emergency_out))
            self.update_status('File write failed. Backup file at: {}'.format(emergency_out))
            raise
        
        # Update the index value in the user interface
        self.file_index.delete(0, tk.END)
        self.file_index.insert("0", str(self.II + 1))

    def acquireImages(self):
        ''' Acquire a single image with the currently
        setup image acquisition settings.
        
        Will be called by onAcquireSingle, onAcquireFocal, etc.
        
        '''
        # Stop an ongoing acquisition
        self.stopAcqusition()
        
        self.update_status('Acquiring image ...')
        
        # Get the acquisition time
        self.acqTime = time.time()

        self.Ill.BeamBlanked = False
        
        # Acquire the image
        acquiredImageSet = self.Acq.AcquireImages()

        self.Ill.BeamBlanked = True
        
        with safearray_as_ndarray:
            self.imageData = acquiredImageSet(0).AsSafeArray.T # get data as ndarray oriented properly

        # Get the current pixel size
        self.getPixelSize()
        
        # Show the image in the main window
        self.display_array(self.imageData) # add the image to the figure
        
        self.update_status('Finished Acquisition image ...')
    
if __name__ == "__main__":
    
    # Parse the arguments
    parser = argparse.ArgumentParser(description='Acquire sets of STEM images.')

    # Allow user to set TeamStage or Compustage
    parser.add_argument('--teamstage', '-t', action='store_const', const=True, default=False)
    parser.add_argument('--compustage', '-c', action='store_const', const=True, default=True)
    parser.add_argument('--fourdcamera', '-d', action='store_const', const=True, default=False, help='Enable 4D Camera acquisition tab')
    parser.add_argument('-v','--version', action='version', version='%(prog)s {}'.format(version))

    args = parser.parse_args()
    if args.teamstage:
        stage_type = 'teamstage'
    else:
        stage_type = 'compustage'
    print('Stage type = {}'.format(stage_type))
    fourd_camera = False
    if args.fourdcamera:
        fourd_camera = True
        
    
    root = tk.Tk()
    app = STEM_experiments(root, stage_type=stage_type, fourd_camera=fourd_camera)
    root.mainloop()