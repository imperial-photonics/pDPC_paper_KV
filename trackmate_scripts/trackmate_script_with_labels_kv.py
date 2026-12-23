import sys
 
from fiji.plugin.trackmate import Model
from fiji.plugin.trackmate import Settings
from fiji.plugin.trackmate import TrackMate
from fiji.plugin.trackmate import SelectionModel
from fiji.plugin.trackmate import Logger
from fiji.plugin.trackmate.detection import LogDetectorFactory
from fiji.plugin.trackmate.detection import LabeImageDetectorFactory
from fiji.plugin.trackmate.tracking.sparselap import SparseLAPTrackerFactory
from fiji.plugin.trackmate.tracking import LAPUtils
from fiji.plugin.trackmate.action import ExportTracksToXML

from fiji.plugin.trackmate.providers import SpotAnalyzerProvider
from fiji.plugin.trackmate.providers import EdgeAnalyzerProvider
from fiji.plugin.trackmate.providers import TrackAnalyzerProvider

from ij import IJ
from ij import WindowManager
import java.io.File as File
import fiji.plugin.trackmate.visualization.hyperstack.HyperStackDisplayer as HyperStackDisplayer
import fiji.plugin.trackmate.features.FeatureFilter as FeatureFilter
import fiji.plugin.trackmate.features.track.TrackDurationAnalyzer as TrackDurationAnalyzer
import fiji.plugin.trackmate.io.TmXmlWriter as TmXmlWriter

##### Added in to try export as csv KarishmaValand-04-12-2023
#@ TrackMate tm
#@ File (style="save") csvFileSpots
#@ File (style="save") csvFileTracks
#@ File (style="save") csvFileAllSpots
from fiji.plugin.trackmate.visualization.table import TrackTableView
from fiji.plugin.trackmate.visualization.table import AllSpotsTableView
from fiji.plugin.trackmate import SelectionModel
from fiji.plugin.trackmate.gui.displaysettings import DisplaySettings
##### 
    

			# Get currently selected image
			
imp = WindowManager.getCurrentImage()
imp.show()
title = imp.getTitle()
IJ.log(title)   
			#----------------------------
			# Create the model object now
			#----------------------------
    
model = Model()

# Send all messages to ImageJ log window.
model.setLogger(Logger.IJ_LOGGER)   
          
			#------------------------
			# Prepare settings object
			#------------------------
       
settings = Settings(imp)
# settings.setFrom(imp)
       
			# Configure detector - We use the Strings for the keys
			
settings.detectorFactory = LabeImageDetectorFactory()
settings.detectorSettings = { 
'TARGET_CHANNEL' : 1, 
'SIMPLIFY_CONTOURS' : True
}  
     
			# Configure tracker - We want to allow merges and fusions
settings.trackerFactory = SparseLAPTrackerFactory()
settings.trackerSettings = LAPUtils.getDefaultLAPSettingsMap() # almost good enough
settings.trackerSettings['LINKING_MAX_DISTANCE'] = 20.0
settings.trackerSettings['GAP_CLOSING_MAX_DISTANCE']=20.0
settings.trackerSettings['MAX_FRAME_GAP']= 1
settings.trackerSettings['ALLOW_TRACK_SPLITTING'] = False
settings.trackerSettings['SPLITTING_MAX_DISTANCE'] = 20.0
settings.trackerSettings['ALLOW_TRACK_MERGING'] = False
 
			# Add ALL the feature analyzers known to TrackMate
			
settings.addAllAnalyzers();


			# Configure spot filters - Classical filter on quality
filter1 = FeatureFilter('AREA', 50, True)
settings.addSpotFilter(filter1)

			# Configure track filters - We want to get rid of the two immobile spots at 
			# the bottom right of the image. Track displacement must be above 10 pixels.

filter2 = FeatureFilter('TRACK_DURATION', 24, True)
settings.addTrackFilter(filter2)
       
			#-------------------
			# Instantiate plugin
			#-------------------
    
trackmate = TrackMate(model, settings)
       
			#--------
			# Process
			#--------
    
ok = trackmate.checkInput()
if not ok:
    sys.exit(str(trackmate.getErrorMessage()))
    
ok = trackmate.process()
if not ok:
    sys.exit(str(trackmate.getErrorMessage()))
       
			#----------------
			# Display results
			#----------------
directory = '/Users/valandk/Karishma/data/2024-04-12_KV_repeat/seg_160524/'
outfilename = title;
outFile = File(directory, outfilename + "_tracks.xml")
ExportTracksToXML.export(model, settings, outFile)

outFile = File(directory, outfilename + "_model.xml")
writer = TmXmlWriter(outFile)
writer.appendModel(model)
writer.appendSettings(settings)
writer.writeToFile()
print "All Done!"


##### Added in to try export as csv KarishmaValand-04-12-2023 = WORKS!
##### Changed 'tm' to 'trackmate' and 'csvFileSpots' to 'outFile'
# Create default SelectionModel and DisplaySettings
sm = SelectionModel(trackmate.getModel())
ds = DisplaySettings()

# Save spot and track statistics
outFile = File(directory, outfilename + "_model.csv")
trackTableView = TrackTableView(trackmate.getModel(), sm, ds)
trackTableView.getSpotTable().exportToCsv(outFile)
trackTableView.getTrackTable().exportToCsv(outFile)

# Save all spots table
spotsTableView = AllSpotsTableView(trackmate.getModel(), sm, ds)
spotsTableView.exportToCsv(outFile.getAbsolutePath())
print "csv saved!"
#####




			# Echo results with the logger we set at start:
model.getLogger().log(str(model))	