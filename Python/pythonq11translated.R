
#load in packages needed for data analysis and statistics
library(tidyverse)
library(ggplot2)

#define input and output names
INPUT_CSV <- "growth_data.csv"
OUTPUT_PNG <- "R_growth_plot.png"

#define order of the test groups
GROUP_ORDER <- c("Control", "Pesticide")

#assign colors to the test groups
COLOURS <- c("Control" = "steelblue", "Pesticide" = "darkorange")

#set figure dimesions and resolution
FIGURE_SIZE <- c(11, 7)
DPI <- 300

#set growth line aesthetics
SHOW_INDIVIDUALS <- TRUE
INDIVIDUAL_ALPHA <- 0.15

#set error bar capsize
ERROR_BAR_CAPSIZE <- 0.2

#define the fuction to read in the data set csv
load_data <- function(filename) {
    df <- read.csv(filename)
    #define columns required for the analysis and check for missing columns
    required_columns <- c("group", "individual", "time", "length")
    missing <- setdiff(required_columns, colnames(df))

    #stop the function is any of the required columns are missing
    if (length(missing) > 0) {stop("Missing required columns: ", paste(missing, collapse=", "))}

    #convert the datatype of the time and length columns to numeric values
    df$time <- as.numeric(df$time)
    df$length <- as.numeric(df$length)

    #check for missing or NA values
    if (any(is.na(df$time)) | any(is.na(df$length))) {stop("Error with numerical values")}

    #sort the data by group, individual and time
    df <- df %>% arrange(group, individual, time)

    return(df)}

#define function to calculate the summary statistics, and group by test group and time
calculate_summary <- function(df) {
    summary <- df %>% 
        group_by(group, time) %>%
        summarise(
            mean = mean(length),
            sd = sd(length),
            n = n()
         ) %>%
        ungroup()

    #calculate the standard error mean
    summary$sem <- summary$sd / sqrt(summary$n)
    return(summary)}

#define a fucntion to plot growth against days
plot_growth <- function(df, summary) {
    #create an empty plot to add items to
    p <- ggplot()
    #filter both test group datasets to extract only the selected groups
    df <- df %>% filter(group %in% GROUP_ORDER)
    summary <- summary %>% filter(group %in% GROUP_ORDER)

    #check whether each test group has data and print a warning if the data is not there
    for (group in GROUP_ORDER) {
        if (!(group %in% df$group)) {
            print(paste("Warning: No data for group", group))}}

    #plot the growth lines and only draws them if the variable is TRUE
    if (SHOW_INDIVIDUALS) {
        p <- p + geom_line(
            data = df,
            aes(x = time, y = length,
                colour = group,
                #makes sure that each individual has its own separate line within its group
                group = interaction(group, individual)),
            #line aesthetics
            alpha = INDIVIDUAL_ALPHA,
            linewidth = 1)
        }

    #plot mean length over time for each test group
    p <- p + geom_line(
        data = summary, 
        aes(x = time, y = mean, colour = group),
        linewidth = 1
        )

    #add points representing the mean length at each time
    p <- p + geom_point(
        data = summary, 
        aes(x = time, y = mean, colour = group),
        size = 2)

    #add errorbars the show the mean ± SEM
    p <- p + geom_errorbar(
        data = summary,
        aes(x = time,
            ymin = mean - sem,
            ymax = mean + sem,
            colour = group),
        width = ERROR_BAR_CAPSIZE)

    #assign colors to each group and define the legend and labels
    p <- p + scale_colour_manual(
        values = COLOURS,
        breaks = GROUP_ORDER,
        labels = paste0(GROUP_ORDER, " (mean ± SEM)"))

    #add the plot title and axis labels
    p <- p + labs(
        title = "Growth: Control vs Pesticide",
        x = "Time (days)",
        y = "Length (mm)",
        colour = NULL
        )

    #applying a theme and customizing aesthetics
    p <- p + theme_minimal() +
        theme(
            plot.title = element_text(size = 16, face = "bold"),
            axis.title = element_text(size = 13),
            panel.grid.major = element_line(linewidth = 0.25),
            legend.text = element_text(size = 12))

    #save the plot using the dimesions and resolutions stated in the beginning of the script.
    ggsave( 
        filename = OUTPUT_PNG,
        plot = p,
        width = FIGURE_SIZE[1],
        height = FIGURE_SIZE[2],
        dpi = DPI,

        units = "in")

    print(p)}

#define main function to run analysis and load input dataset
main <- function() {
    df <- load_data(INPUT_CSV)
    print(paste("Loaded", nrow(df), "measurements"))
    print("Groups:")
    print(table(df$group))

    #calculate and display summary stats
    summary <- calculate_summary(df)
    print("Summary statistics:")
    print(summary)
    plot_growth(df, summary)
    print(paste("Figure saved to:", OUTPUT_PNG))}

#call main function to run the code.
main()

    