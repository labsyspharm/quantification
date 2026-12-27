#Script for parsing command line arguments and running single-cell
#data extraction functions
#Joshua Hess
from . import ParseInput

def main():
    # Spawned geometry workers do not need pandas, h5py or the image readers.
    from . import SingleCellDataExtraction

    #Parse the command line arguments
    args = ParseInput.ParseInputDataExtract()
    #Run the MultiExtractSingleCells function
    SingleCellDataExtraction.MultiExtractSingleCells(**args)

if __name__ == '__main__':
    main()
