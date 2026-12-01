from butterflies import Butterflies, PeaksPostProcessing

class PeakExtractionPipeline:
    def __init__(self, DATA_PATH, DF_FILE, ST_FILE, TT_FILE):
        self.DATA_PATH = DATA_PATH
        
        self.DF_FILE = DF_FILE
        self.ST_FILE = ST_FILE
        self.TT_FILE = TT_FILE

    def run(self, effort_req: dict | None = None, sigma: float = 7, distance: int = 3):

        butterflies = Butterflies(self.DATA_PATH, self.DF_FILE, self.ST_FILE, self.TT_FILE)

        if effort_req is not None:
            butterflies.effort_req = effort_req

        for winters in [False, True]:
            butterflies.generate_peaks_csv(winters=winters, sigma=sigma, distance=distance)

            for combine, favor in [(True, 'O'), (True, 'S'),
                                   (False, 'O'), (False, 'S')]:
                
                ppp = PeaksPostProcessing(dataset=butterflies, winters=winters)
                ppp.add_nullpeaks(combine=combine, favor=favor)

            butterflies._siteyear_cache.clear()

if __name__ == '__main__':
    DATA_PATH = '~/Desktop/Perhosten_kesa/Data/'
    DF_FILE = 'Butterfly_toRecbase_V4_2Feb2026.csv'
    ST_FILE = 'Butterflies_European&Maghreb_StateTable.csv'
    TT_FILE = 'Butterflies_European&Maghreb_TraitsTable_wVolFIN.csv'

    # TT_FILE_Boloria_celestre = 'Vol_maxFIN_Boloria_celestre.csv'
    # pep = PeakExtractionPipeline(DATA_PATH, DF_FILE, ST_FILE, TT_FILE_Boloria_celestre)

    pep = PeakExtractionPipeline(DATA_PATH, DF_FILE, ST_FILE, TT_FILE)

    # effort_req = {1: {'at_latest': 365, 'earliest': 0, 'days_th': 3},
    #               2: {'at_latest': 130, 'earliest': 230, 'days_th': 6},
    #               3: {'at_latest': 130, 'earliest': 230, 'days_th': 9}
    #               }
    # pep.run(effort_req = effort_req)
    pep.run()