macro "Batch DAPI-NeuN counting (all TIFFs in folder)" {

    // Choose the folder that contains the TIFF files to analyze.
    root = getDirectory("Choose folder containing TIFF files");
    if (root=="") exit("No folder selected.");

    // Enter one fixed NeuN mean-intensity cutoff for the entire batch.
    // Keep this identical across all images you want to compare.
    neunThreshold = getNumber(
        "NeuN-positive cutoff (Mean gray value; use one cutoff for the whole batch):",
        400
    );

    outDir = root + "Cellpose_NeuN_batch/";
    roiDir = outDir + "ROIs/";
    cellDir = outDir + "Per_cell/";
    qcDir = outDir + "QC/";

    File.makeDirectory(outDir);
    File.makeDirectory(roiDir);
    File.makeDirectory(cellDir);
    File.makeDirectory(qcDir);

    summaryPath = outDir + "NeuN_DAPI_summary.csv";
    File.saveString(
        "File,A_DAPI,B_DAPI_NeuN,Ratio_B_over_A,Measured_ROIs,NeuN_threshold\n",
        summaryPath
    );

    list = getFileList(root);

    totalTifs = 0;
    processedTifs = 0;

    run("ROI Manager...");

    for (i = 0; i < list.length; i++) {

        name = list[i];
        lower = toLowerCase(name);

        // Process only top-level .tif / .tiff files in the selected folder.
        if (!(endsWith(lower, ".tif") || endsWith(lower, ".tiff")))
            continue;

        totalTifs++;
        showStatus("Processing " + totalTifs + ": " + name);

        run("Close All");
        roiManager("Reset");
        run("Clear Results");

        path = root + name;
        base = File.getNameWithoutExtension(name);

        open(path);
        rawTitle = getTitle();

        // Split channels: C1 = DAPI, C2 = NeuN
        run("Split Channels");

        dapiInput = "C1-" + rawTitle;
        neunInput = "C2-" + rawTitle;

        dapiTitle = base + "_DAPI_MAX";
        neunTitle = base + "_NeuN_MAX";

        makeMaxProjection(dapiInput, dapiTitle);
        makeMaxProjection(neunInput, neunTitle);

        // Fixed Cellpose-SAM settings: diameter 8, min size 24, resample ON, cell probability -6.0.
        selectImage(dapiTitle);
        run(
            "Cellpose-SAM...",
            "cp_model=cpsam_v2 custom_model= cell_diameter=8 chan0=1 chan1=None chan2=None min_size=24 normalize=true resample=true return_rois=true cellprob_threshold=-6.0 flow_threshold=1.0 tile_overlap=0.1 niter=0 compute_flows=false mode_3d=None stitch_threshold=0.0 flow3d_smooth=0 torchversion=cpu usegpu=true"
        );

        A = roiManager("count");
        B = 0;
        measured = 0;

        perCellPath = cellDir + base + "_per_cell.csv";
        File.saveString(
            "File,ROI_ID,Area,NeuN_Mean,NeuN_Positive,NeuN_threshold\n",
            perCellPath
        );

        if (A > 0) {

            roiManager("Save", roiDir + base + "_DAPI_ROIs.zip");

            // Measure NeuN intensity inside every DAPI-derived ROI
            selectImage(neunTitle);
            run("Set Measurements...", "area mean display redirect=None decimal=3");
            run("Clear Results");
            roiManager("Select All");
            roiManager("Measure");

            measured = nResults;

            for (r = 0; r < measured; r++) {

                areaValue = getResult("Area", r);
                meanValue = getResult("Mean", r);

                positive = 0;
                if (meanValue >= neunThreshold) {
                    positive = 1;
                    B++;
                }

                File.append(
                    base + "," +
                    (r + 1) + "," +
                    d2s(areaValue, 3) + "," +
                    d2s(meanValue, 3) + "," +
                    positive + "," +
                    d2s(neunThreshold, 3) + "\n",
                    perCellPath
                );
            }

            // Save DAPI segmentation QC image
            selectImage(dapiTitle);
            roiManager("Show All");
            run("Flatten");
            rename(base + "_DAPI_ROI_QC");
            saveAs("PNG", qcDir + base + "_DAPI_ROI_QC.png");
            close();
        }

        ratioText = "NaN";
        if (A > 0) ratioText = d2s(B / A, 4);

        File.append(
            base + "," +
            A + "," +
            B + "," +
            ratioText + "," +
            measured + "," +
            d2s(neunThreshold, 3) + "\n",
            summaryPath
        );

        processedTifs++;

        run("Close All");
        roiManager("Reset");
        run("Clear Results");
    }

    showStatus("Batch complete");
    showMessage(
        "Batch complete",
        "Processed TIFF files: " + processedTifs + "\n\n" +
        "A = total DAPI ROIs\n" +
        "B = DAPI+/NeuN+ ROIs\n" +
        "Ratio = B/A\n\n" +
        "Summary:\n" + summaryPath
    );
}


function makeMaxProjection(inputTitle, outputTitle) {

    selectImage(inputTitle);
    getDimensions(w, h, c, z, t);

    if (z > 1) {
        run("Z Project...", "projection=[Max Intensity]");
        rename(outputTitle);

        selectImage(inputTitle);
        close();
    } else {
        rename(outputTitle);
    }
}
