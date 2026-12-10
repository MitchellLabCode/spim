dataDir     = "/project/npmitchell/path/to/your/data_with_dataset.xml_in_it/";
bboxName    = "Bounding Box 7 (853x1793x781px)";     // create this in Bigstitcher beforehand, it must include dimensions with this formatting
niterations = "5";                 // 
outDir      = dataDir + "deconvolved32bit_ch1/";
ch          = "1";
block_x     = "1024";       // dimensions of block for computing; input whatever worked for debugging
block_y     = "1000";
block_z     = "560";

 passedArgument = call("java.lang.System.getenv", "SLURM_ARRAY_TASK_ID"); 

// ---- dataset / views selection ----
opts0 = "select="+dataDir+"dataset.xml process_angle=[All angles] process_channel=[Single channel (Select from List)] " ;
opts1 = "process_illumination=[All illuminations] process_tile=[All tiles] process_timepoint=[Multiple Timepoints (Select from List)] " ;
opts2 = "processing_channel=[channel "+ch+"] timepoint_"+passedArgument+" " ;

// ---- deconvolution settings ----
opts3 = "bounding_box=["+bboxName+"] downsampling=1 " ;
opts4 = "input_image_s=Cached weight_image_s=Cached " ;                  //can change Cached to Precompute Image if you have the RAM
opts5 = "initialize_with=[Blurred, fused image (suggested, higher compute effort)] " ;
opts6 = "type_of_iteration=[Efficient Bayesian - Optimization I (fast, precise)] ";
opts7 = "fast_sequential_iterations osem_acceleration=1.0 number_of_iterations="+niterations+" " ;
opts8 = "use_tikhonov_regularization tikhonov_parameter=0.0060 " ;   
opts9 = "compute=[specify maximal blocksize manually] compute_on=[CPU (Java)] " ;    
// 'Adjust blending & grouping parameters' left OFF (it opens an extra dialog)


// ----specifying block size ----
opts10 = "compute_blocksize_x="+block_x+" compute_blocksize_y="+block_y+" compute_blocksize_z="+block_z+" " ;
opts11 = "remove_empty_blocks deconvolved_image_block_size=64 cache_block_size=32 cache_max_num_blocks=10000 " ;

// ---- output ----
opts12 = "produce=[Each timepoint & channel] fused_image=[Save as (compressed) TIFF stacks] output_file_directory="+outDir+" " ;

options = opts0 + opts1 + opts2 + opts3 + opts4 + opts5 + opts6 + opts7 + opts8 + opts9 + opts10 + opts11 + opts12 ;

print("Running with options:\n" + options);
run("Deconvolution", options);
eval("script", "System.exit(0);");
