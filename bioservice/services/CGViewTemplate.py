import datetime



def setLegendItems(geneTypes, cgviewJSON):
    legend_items = []
    color_palette = [
        "rgba(0,75,153,0.5)", "rgba(75,123,153,0.5)", "rgba(0,0,153,0.5)",
        "rgba(153,0,153,0.5)", "rgba(0,153,53,0.5)", "rgba(255,165,0,0.5)", "rgba(255,0,0,0.5)"
    ]
    for i, gene_type in enumerate(geneTypes):
        legend_items.append({
            "name": gene_type,
            "swatchColor": color_palette[i % len(color_palette)]
        })
    legend_items.append(
        {"name": "CDS - FWD", 'swatchColor': 'rgba(101,52,252,1)'},
    )
    legend_items.append(
        {"name": "CDS - REV", 'swatchColor': 'rgba(252,52,101,1)'},
    )
    legend_items.append(
        {"name": "GC Content", 'swatchColor': 'rgba(0,0,0,1)'},
    )
    legend_items.append(
        {'name':'GC Skew+', 'swatchColor': 'rgba(0,153,0,1)'},
    )
    legend_items.append(
        {'name': 'GC Skew-', 'swatchColor': 'rgba(153,0,153,1)'}
    )

    cgviewJSON['cgview']['legend']['items'] = legend_items
    return cgviewJSON

def getTemplate(accession):
        
    genome_data = {
        "cgview": {
            "version": "1.1.0",
            "created": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "id": accession,
            "name": " ", 
            "geneticCode": "1",
            "settings": {
                "backgroundColor": "white",
                "showShading": True,
                "arrowHeadLength": 0.3
            },
            "backbone": {
                "thickness": 5,
                "color": "grey",
                "colorAlternate": "rgb(200, 200, 200)",
                "decoration": "arrow"
            },
            "ruler": {
                "font": "sans-serif, plain, 10",
                "color": "black"
            },
            "dividers": {
                "slot": {
                    "thickness": 1,
                    "color": "black",
                    "spacing": 1
                },
                "track": {
                    "thickness": 1,
                    "color": "black",
                    "spacing": 1
                }
            },
            "annotation": {
                "font": "sans-serif, plain, 12",
                "onlyDrawFavorites": False
            },
            "sequence": {
                "font": "sans-serif, plain, 14",
                "color": "black",
                "contigs": []
            },
            "captions": [
                {
                    "name": " ",
                    "position": "top-left",
                    "font": "mako, plain, 24",
                    "fontColor": "black",
                    "backgroundColor": "rgba(200,200,200,0.75)"
                }
            ],
            "legend": {
                "position": "bottom-right",
                "textAlignment": "left",
                "defaultFont": "mako, plain, 14",
                "defaultFontColor": "black",
                "backgroundColor": "rgba(200,200,200,0.75)",
                "items": []
            },
            "features": [],
            "plots": [],
            "tracks": [
                {
                    "name": "Protein-Coding Genes",
                    "separateFeaturesBy": "strand",
                    "position": "inside",
                    "dataType": "feature",
                    "dataMethod": "source",
                    "dataKeys": "PROTEIN_CODING"
                },
                {
                    "name": "Non-Protein-Coding Genes",
                    "separateFeaturesBy": "strand",
                    "position": "inside",
                    "dataType": "feature",
                    "dataMethod": "source",
                    "dataKeys": "NON_PROTEIN_CODING"
                },
                {
                    "name": "GC Content",
                    "thicknessRatio": 2,
                    "position": "inside",
                    "dataType": "plot",
                    "dataMethod": "source",
                    "dataKeys": "gc-content"
                }
            ]
        }
    }
    
    return genome_data